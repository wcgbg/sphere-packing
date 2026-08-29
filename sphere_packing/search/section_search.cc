#include "sphere_packing/search/section_search.h"

#include "sphere_packing/base/published_records.h"
#include "sphere_packing/linalg/lattice_ops.h"
#include "sphere_packing/linalg/linalg.h"
#include "sphere_packing/linalg/saturation.h"
#include "sphere_packing/search/bounded_memo.h"
#include "sphere_packing/search/cluster_engine.h"
#include "sphere_packing/search/simplex_score.h"

#include "absl/log/check.h"
#include "absl/log/log.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <format>
#include <map>
#include <mutex>
#include <random>
#include <set>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace antipode::search {
namespace {

// Cooperative stop flag (see RequestStop/StopRequested). Lock-free so the CLI's
// SIGINT handler can set it; polled by the chains and the launch loop.
std::atomic<bool> g_stop{false};

// Renders a small integer matrix (a section basis / Gram) for a log line: one
// bracketed row per line, indented under the message.
std::string FormatMat(const IntMat &m) {
  std::string s;
  for (long i = 0; i < m.Rows(); ++i) {
    s += "\n    [";
    for (long j = 0; j < m.Cols(); ++j) {
      if (j)
        s += ", ";
      s += m(i, j).get_str();
    }
    s += "]";
  }
  return s;
}

// Exact memo key: the lower triangle of the reduced actual Gram, verbatim.
// Two different keys can name congruent sections (LLL is not canonical) --
// that costs a duplicate engine call, never a wrong score.
std::string GramKey(const IntMat &kg) {
  std::string key;
  for (long i = 0; i < kg.Rows(); ++i)
    for (long j = 0; j <= i; ++j) {
      key += kg(i, j).get_str();
      key += ',';
    }
  return key;
}

// The shared, exactly-ordered list of the best distinct sections seen.
class TopList {
public:
  TopList(size_t keep) : keep_(keep) {}

  // Inserts a fresh (memo-miss) find; keeps the exact top `keep_` by
  // (delta2, key) -- the key tiebreak makes the surviving set independent of
  // insertion order, hence of thread scheduling.
  void Insert(const std::string &key, ScoredSection find, bool verbose,
              int dim) {
    std::lock_guard<std::mutex> lock(mu_);
    if (best_.count(key))
      return; // another chain already recorded this section
    if (verbose && (best_.empty() || find.delta2 > best_delta2_))
      LOG(INFO) << std::format(
          "dim {}: new best delta = {:.6g} (s = {}, beta = {}{})", dim,
          std::sqrt(find.delta2.get_d()), find.s, find.beta.get_str(),
          find.truncated ? ", truncated" : "");
    if (best_.empty() || find.delta2 > best_delta2_)
      best_delta2_ = find.delta2;
    order_.emplace(std::make_pair(find.delta2, key));
    best_.emplace(key, std::move(find));
    if (best_.size() > keep_) {
      // Drop the worst (smallest delta2, then largest key -- the reverse of
      // the keep order).
      auto worst = order_.begin();
      best_.erase(worst->second);
      order_.erase(worst);
    }
  }

  // Best-first extraction (called after the chains join; single-threaded).
  std::vector<ScoredSection> Extract() {
    std::vector<ScoredSection> out;
    out.reserve(best_.size());
    for (auto it = order_.rbegin(); it != order_.rend(); ++it)
      out.push_back(std::move(best_.at(it->second)));
    return out;
  }

private:
  struct OrderLess {
    bool operator()(const std::pair<Rat, std::string> &a,
                    const std::pair<Rat, std::string> &b) const {
      if (a.first != b.first)
        return a.first < b.first;
      return a.second > b.second; // larger key = worse, so it drops first
    }
  };

  size_t keep_ = 0;
  std::mutex mu_;
  Rat best_delta2_;
  std::map<std::string, ScoredSection> best_;
  std::set<std::pair<Rat, std::string>, OrderLess> order_;
};

} // namespace

void RequestStop() { g_stop.store(true, std::memory_order_relaxed); }
bool StopRequested() { return g_stop.load(std::memory_order_relaxed); }

IntMat SaturatedSection(const IntMat &lambda_basis, const IntMat &tuple) {
  // One-off convenience form (tests, external callers); RunSectionSearch holds
  // a linalg::LatticeSaturator so the ambient adjugate is not recomputed per
  // proposal. SaturateRowSpan is saturated by construction, so the result is
  // the FULL section (spec pitfall 1), whatever sublattice the tuple itself
  // generated.
  return linalg::LatticeSaturator(lambda_basis).SaturateReduced(tuple);
}

SectionSearchResult RunSectionSearch(const lattices::Ambient &ambient,
                                     const ShellPool &pool,
                                     const SectionSearchOptions &opts) {
  const auto t_start = std::chrono::steady_clock::now();
  const IntMat &lambda = *ambient.basis;
  const long n = lambda.Rows();
  const int k = opts.k;
  CHECK(k >= 1 && k < n);
  const int dim = static_cast<int>(n) - k;

  const std::optional<Factored> delta2_record = base::RecordDelta2(dim);
  CHECK(delta2_record.has_value()) << "dimension " << dim
                                   << " has no tabulated delta^2 record; "
                                      "searching it would chase a false target";
  const Rat delta2_record_rat = delta2_record->ToRat();

  // The work list: the open-ended chain sequence 0, 1, 2, ... (until
  // RequestStop) or exactly opts.chain_indices (a replay of specific chains;
  // the counter then yields list positions).
  const std::vector<int64_t> &only = opts.chain_indices;
  for (const int64_t c : only)
    CHECK_GE(c, 0) << "negative chain index";
  const int64_t chains =
      !only.empty() ? static_cast<int64_t>(only.size()) : INT64_MAX;
  CHECK_GT(chains, 0);

  // Shared state.
  const linalg::LatticeSaturator saturator(lambda);
  BoundedMemo<double> memo(opts.memo_max_entries); // log delta^2 per Gram key
  TopList top(opts.top_keep);
  std::atomic<long> evals{0}, memo_hits{0}, proposals{0}, degenerate{0},
      restarts{0};

  // The minimal shell, for perturbation vectors u.
  const ShellPool::Shell &min_shell = pool.shells()[0];

  // Filled by evaluate() on a memo miss that beat the delta^2 record, so the
  // calling chain can log the winning packing exactly once (memo hits do not
  // re-log).
  struct Delta2BeatInfo {
    bool fresh =
        false; // this call is the memo miss that first beat the delta^2 record
    Rat delta2;
    long s = 0;
    Rat beta;
  };

  // Evaluate the (saturated, reduced) section: memoized SimplexScore nav
  // score (an exact lower bound, so its delta^2 record verdicts are sound; the
  // final re-score replaces every nav-time field with full-engine values).
  auto evaluate = [&](const IntMat &basis, const IntMat &kg,
                      Delta2BeatInfo *delta2_beat = nullptr) -> double {
    const std::string key = GramKey(kg);
    if (const std::optional<double> hit = memo.Find(key)) {
      memo_hits.fetch_add(1, std::memory_order_relaxed);
      return *hit;
    }
    ScoredSection find;
    find.k_basis = basis;
    find.k_gram = kg;
    const SimplexResult r = SimplexScore(kg, ambient.mu, dim);
    find.delta2 = r.delta2;
    find.s = r.s;
    find.beta = r.beta;
    find.scored_beta_cap = ambient.mu; // the scorer's only cap: beta < mu
    find.truncated = true;             // a lower bound by construction
    find.beats_delta2_record = r.delta2 > delta2_record_rat;
    find.ties_delta2_record = r.delta2 == delta2_record_rat;
    evals.fetch_add(1, std::memory_order_relaxed);
    const double log_d2 = std::log(find.delta2.get_d());
    memo.Insert(key, log_d2);
    if (delta2_beat && find.beats_delta2_record) {
      delta2_beat->fresh = true;
      delta2_beat->delta2 = find.delta2;
      delta2_beat->s = find.s;
      delta2_beat->beta = find.beta;
    }
    top.Insert(key, std::move(find), opts.verbose, dim);
    return log_d2;
  };

  // A fresh random tuple with a rank-k saturation.
  auto random_state = [&](std::mt19937_64 &rng, IntMat *basis, IntMat *kg) {
    for (int attempt = 0; attempt < 200; ++attempt) {
      IntMat tuple(k, n);
      for (int i = 0; i < k; ++i)
        tuple.SetRow(i, pool.Get(pool.SampleIndex(rng, opts.shell_bias)));
      IntMat sat = saturator.SaturateReduced(tuple);
      if (sat.Rows() != k)
        continue;
      *kg = linalg::ActualGram(sat, ambient.scale);
      *basis = std::move(sat);
      return;
    }
    LOG(FATAL) << "could not sample a rank-" << k << " tuple from the pool";
  };

  // Logs a delta^2-record-beating section (the packing) together with the
  // (seed, chain) that produced it, so the exact run can be reproduced. Only
  // the memo miss that first beat the delta^2 record logs; later hits on the
  // same section stay quiet.
  auto log_delta2_beat = [&](int64_t chain, const Delta2BeatInfo &delta2_beat,
                             const IntMat &basis) {
    if (!delta2_beat.fresh)
      return;
    LOG(INFO) << std::format(
        "*** dim {} BEATS DELTA^2 RECORD *** delta = {:.6g} (delta^2 = {}), s "
        "= {}, "
        "beta = {} @ seed = {}, chain = {} (reproduce with --seed={} "
        "--only_chains={}); section basis (scaled ambient coords):{}",
        dim, std::sqrt(delta2_beat.delta2.get_d()),
        delta2_beat.delta2.get_str(), delta2_beat.s, delta2_beat.beta.get_str(),
        opts.seed, chain, opts.seed, chain, FormatMat(basis));
  };

  auto run_chain = [&](int64_t chain) {
    if (StopRequested())
      return; // a Ctrl-C arrived before this chain started
    LOG(INFO) << std::format("k={}, chain {} starting", k, chain);
    std::seed_seq seq{opts.seed, static_cast<uint64_t>(chain)};
    std::mt19937_64 rng(seq);
    std::uniform_real_distribution<double> unif(0.0, 1.0);

    IntMat basis, kg;
    if (!opts.seeds.empty()) {
      const IntMat &seed = opts.seeds[chain % opts.seeds.size()];
      CHECK_EQ(seed.Rows(), k) << "seed section has the wrong rank";
      IntMat sat = saturator.SaturateReduced(seed);
      CHECK_EQ(sat.Rows(), k);
      kg = linalg::ActualGram(sat, ambient.scale);
      basis = std::move(sat);
    } else {
      random_state(rng, &basis, &kg);
    }
    Delta2BeatInfo delta2_beat;
    double log_score = evaluate(basis, kg, &delta2_beat);
    log_delta2_beat(chain, delta2_beat, basis);
    double chain_best = log_score;
    long since_improve = 0;

    const double cool =
        (opts.iters > 1)
            ? std::pow(opts.t1 / opts.t0, 1.0 / double(opts.iters - 1))
            : 1.0;
    double temp = opts.t0;

    for (long it = 0; it < opts.iters; ++it, temp *= cool) {
      if (StopRequested())
        break; // Ctrl-C: wind this chain down promptly
      proposals.fetch_add(1, std::memory_order_relaxed);

      if (since_improve > opts.stagnation_restart) {
        random_state(rng, &basis, &kg);
        delta2_beat = Delta2BeatInfo{};
        log_score = evaluate(basis, kg, &delta2_beat);
        log_delta2_beat(chain, delta2_beat, basis);
        chain_best = std::max(chain_best, log_score);
        since_improve = 0;
        restarts.fetch_add(1, std::memory_order_relaxed);
        continue;
      }

      // Propose: swap a row for a pool vector, or perturb a row by a minimal
      // vector. The tuple inherits the current state's rows (the saturated
      // LLL basis), so moves act on short, canonical generators.
      IntMat tuple = basis;
      std::uniform_int_distribution<int> pick_row(0, k - 1);
      const int i = pick_row(rng);
      if (unif(rng) < opts.p_swap) {
        tuple.SetRow(i, pool.Get(pool.SampleIndex(rng, opts.shell_bias)));
      } else {
        std::uniform_int_distribution<size_t> pick_u(min_shell.begin,
                                                     min_shell.end - 1);
        const IntVec u = pool.Get(pick_u(rng));
        // row_i += u; zero rows lose rank and are rejected below.
        _fmpz_vec_add(tuple.RowPtr(i), tuple.RowPtr(i), u.data(), n);
      }

      IntMat sat = saturator.SaturateReduced(tuple);
      if (sat.Rows() != k) {
        degenerate.fetch_add(1, std::memory_order_relaxed);
        ++since_improve;
        continue;
      }
      IntMat cand_kg = linalg::ActualGram(sat, ambient.scale);
      delta2_beat = Delta2BeatInfo{};
      const double cand_score = evaluate(sat, cand_kg, &delta2_beat);
      log_delta2_beat(chain, delta2_beat, sat);

      const double delta = cand_score - log_score;
      if (delta >= 0 || unif(rng) < std::exp(delta / temp)) {
        basis = std::move(sat);
        kg = std::move(cand_kg);
        log_score = cand_score;
      }
      if (cand_score > chain_best) {
        chain_best = cand_score;
        since_improve = 0;
      } else {
        ++since_improve;
      }
    }
    if (opts.verbose)
      LOG(INFO) << std::format("chain {} done: best log delta^2 {:.4f}", chain,
                               chain_best);
  };

  // Run the chains on a fixed pool of `jobs` worker threads. Each worker pulls
  // the next chain index off a shared atomic counter and runs it, so a worker
  // that stalls in a slow eval (per-eval cost varies wildly) never holds up the
  // others -- they keep claiming indices. Workers stop claiming new chains once
  // StopRequested() is set; a chain already running winds down at its next
  // per-iteration check, so Ctrl-C latency is bounded by one engine eval. The
  // counter is int64 so it can never wrap even with chains = INT32_MAX ("run
  // until Ctrl-C").
  const int32_t jobs =
      opts.jobs > 0 ? opts.jobs
                    : std::max<int32_t>(1, std::thread::hardware_concurrency());
  {
    std::atomic<int64_t> next_chain{0};
    std::vector<std::thread> workers;
    workers.reserve(jobs);
    for (int32_t j = 0; j < jobs; ++j) {
      workers.emplace_back([&] {
        while (!StopRequested()) {
          const int64_t pos =
              next_chain.fetch_add(1, std::memory_order_relaxed);
          if (pos >= chains)
            break;
          run_chain(only.empty() ? pos : only[pos]);
        }
      });
    }
    for (std::thread &t : workers)
      t.join();
  }

  LOG(INFO) << std::format("k={}, all chains done", k);

  // Exact re-score of the distinct top sections at the full cap, under the
  // (generous) final guards: for any find they do not truncate, this is the
  // section's true maximum; a truncated one stays flagged as a lower bound.
  ClusterOptions final_opts;
  if (opts.final_beta_cap.has_value())
    final_opts.beta_cap = *opts.final_beta_cap;
  final_opts.delta2_record = *delta2_record;
  final_opts.max_points = opts.final_max_points;
  final_opts.max_clique_nodes = opts.final_clique_nodes;

  SectionSearchResult res;
  res.dim = dim;
  res.delta2_record = delta2_record->ToRat();
  res.top = top.Extract();

  // Re-score the distinct top sections in parallel. Each find is independent --
  // it reads only its own k_gram and writes only its own fields -- and
  // MaximizeCluster is already called concurrently by the chains, so a shared
  // atomic index over res.top parallelizes cleanly across hardware-concurrency
  // workers. res.top is not resized here, so distinct-element writes are safe.
  {
    std::atomic<size_t> next_find{0};
    std::vector<std::thread> workers;
    auto hc = std::max<int32_t>(1, std::thread::hardware_concurrency());
    workers.reserve(hc);
    for (int32_t j = 0; j < hc; ++j) {
      workers.emplace_back([&] {
        for (;;) {
          const size_t idx = next_find.fetch_add(1, std::memory_order_relaxed);
          if (idx >= res.top.size())
            break;
          ScoredSection &f = res.top[idx];
          ClusterResult r =
              MaximizeCluster(f.k_gram, ambient.mu, dim, final_opts);
          f.delta2 = r.delta2;
          f.s = r.s;
          f.beta = r.beta;
          f.cluster = std::move(r.cluster);
          f.scored_beta_cap = final_opts.beta_cap.has_value()
                                  ? *final_opts.beta_cap
                                  : ambient.mu / 2;
          f.truncated = r.truncated;
          f.beats_delta2_record = r.beats_delta2_record;
          f.ties_delta2_record = r.ties_delta2_record;
        }
      });
    }
    for (std::thread &t : workers)
      t.join();
  }
  std::stable_sort(res.top.begin(), res.top.end(),
                   [](const ScoredSection &a, const ScoredSection &b) {
                     return a.delta2 > b.delta2;
                   });

  res.evals = evals.load();
  res.memo_hits = memo_hits.load();
  res.proposals = proposals.load();
  res.degenerate = degenerate.load();
  res.restarts = restarts.load();
  res.seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - t_start)
          .count();
  return res;
}

} // namespace antipode::search
