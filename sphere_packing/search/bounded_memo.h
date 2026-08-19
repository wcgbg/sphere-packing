// Bounded, sharded, exact-key score memo for the section search
// (section_search).
//
// Why bounded: the searches run open-ended campaigns (--chains defaults to
// "until Ctrl-C") and the original memo -- a tbb::concurrent_unordered_map
// that was never pruned -- grew by one permanent heap entry (key string +
// hash node, a few hundred bytes) per distinct section ever evaluated.
// At the eval rates of the cheap simplex navigator that is
// millions of entries per hour, so multi-hour runs climbed into gigabytes
// and died of OOM. This memo caps resident entries and stays a pure cache:
// keys are exact and verbatim (spec pitfall 7: no lossy hashing, so a
// collision can never return the wrong score), and a dropped entry costs a
// duplicate evaluation, never a wrong result -- every caller treats a miss
// as "compute and re-insert", and the top lists dedup re-inserts by key.
//
// Shape: 64 shards, each a mutex over two generations (fresh/stale) of
// unordered_map. Find checks both; when an insert fills a shard's fresh
// generation, stale is dropped and fresh becomes stale. Annealing chains
// revisit recently-seen sections heavily, so the generational scheme keeps the
// hot half of the cache across resets; resident entries stay within max_entries
// (each generation holds at most max_entries / (2 * kShards)).
#pragma once

#include <algorithm>
#include <cstddef>
#include <functional>
#include <mutex>
#include <optional>
#include <string>
#include <unordered_map>
#include <utility>

namespace antipode::search {

template <typename V> class BoundedMemo {
public:
  // max_entries = 0: no cap (the original behavior; bounded-vs-unbounded
  // equivalence is what section_search_test's BoundedMemoKeepsResults pins
  // down).
  explicit BoundedMemo(size_t max_entries)
      : gen_cap_(max_entries == 0
                     ? 0
                     : std::max<size_t>(1, max_entries / (2 * kShards))) {}

  std::optional<V> Find(const std::string &key) {
    Shard &sh = ShardFor(key);
    std::lock_guard<std::mutex> lock(sh.mu);
    if (auto it = sh.fresh.find(key); it != sh.fresh.end())
      return it->second;
    if (auto it = sh.stale.find(key); it != sh.stale.end())
      return it->second;
    return std::nullopt;
  }

  // First writer wins: two chains that both missed the same key both insert,
  // the map keeps one (their values are equal -- scores are deterministic
  // per section).
  void Insert(const std::string &key, V value) {
    Shard &sh = ShardFor(key);
    std::lock_guard<std::mutex> lock(sh.mu);
    if (gen_cap_ != 0 && sh.fresh.size() >= gen_cap_ &&
        sh.fresh.find(key) == sh.fresh.end()) {
      sh.stale = std::move(sh.fresh);
      sh.fresh.clear(); // moved-from is unspecified; make it empty
    }
    sh.fresh.emplace(key, std::move(value));
  }

private:
  static constexpr size_t kShards = 64;
  struct Shard {
    std::mutex mu;
    std::unordered_map<std::string, V> fresh, stale;
  };

  Shard &ShardFor(const std::string &key) {
    return shards_[std::hash<std::string>{}(key) % kShards];
  }

  const size_t gen_cap_; // per shard, per generation
  Shard shards_[kShards];
};

} // namespace antipode::search
