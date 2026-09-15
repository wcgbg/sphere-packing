#include "sphere_packing/search/shell_pool.h"

#include "sphere_packing/lattices/leech.h"
#include "sphere_packing/linalg/lattice_ops.h"
#include "sphere_packing/linalg/linalg.h"

#include "absl/log/check.h"
#include "absl/log/log.h"
#include "boost/iostreams/filter/gzip.hpp"
#include "boost/iostreams/filtering_stream.hpp"
#include "boost/unordered/concurrent_flat_set.hpp"
#include "tbb/blocked_range.h"
#include "tbb/enumerable_thread_specific.h"
#include "tbb/parallel_for.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstring>
#include <filesystem>
#include <format>
#include <fstream>
#include <limits>
#include <mutex>
#include <numeric>
#include <string>
#include <utility>

namespace antipode::search {

IntVec ShellPool::Get(size_t i) const {
  IntVec v(dim_);
  const int8_t *row = coords_.data() + i * dim_;
  for (int d = 0; d < dim_; ++d)
    v.Set(d, static_cast<long>(row[d]));
  return v;
}

const ShellPool::Shell &ShellPool::ShellOf(size_t i) const {
  for (const Shell &s : shells_)
    if (i >= s.begin && i < s.end)
      return s;
  LOG(FATAL) << "ShellPool::ShellOf: index " << i << " out of range";
}

size_t ShellPool::SampleIndex(std::mt19937_64 &rng,
                              const std::vector<double> &shell_weights) const {
  CHECK(!shells_.empty() && size() > 0) << "sampling from an empty pool";
  CHECK(shell_weights.empty() || shell_weights.size() == shells_.size())
      << "shell_weights size mismatch";
  std::vector<double> w(shells_.size(), 1.0);
  for (size_t s = 0; s < shell_weights.size(); ++s)
    w[s] = shell_weights[s];
  // Never pick an empty shell (a deep shell whose sampling found nothing).
  for (size_t s = 0; s < shells_.size(); ++s)
    if (shells_[s].begin == shells_[s].end)
      w[s] = 0;
  std::discrete_distribution<size_t> pick_shell(w.begin(), w.end());
  const Shell &sh = shells_[pick_shell(rng)];
  std::uniform_int_distribution<size_t> pick(sh.begin, sh.end - 1);
  return pick(rng);
}

void ShellPool::BeginShell(const Int &norm2_scaled) {
  const size_t at = size();
  shells_.push_back(Shell{norm2_scaled, at, at});
}

void ShellPool::Add(const IntVec &v) {
  CHECK(!shells_.empty()) << "Add before BeginShell";
  CHECK_EQ(v.size(), dim_);
  CHECK_EQ(Norm2(v), shells_.back().norm2)
      << "pool vector norm differs from its shell";
  for (long d = 0; d < dim_; ++d) {
    const Int e = v[d];
    CHECK(e >= -128 && e <= 127) << "pool entry does not fit int8";
    coords_.push_back(static_cast<int8_t>(e.get_si()));
  }
  shells_.back().end = size();
}

void ShellPool::AddPacked(const int8_t *row) {
  CHECK(!shells_.empty()) << "AddPacked before BeginShell";
  long n2 = 0; // exact: dim <= 48 entries of |e| <= 127 keep this < 2^23
  for (int d = 0; d < dim_; ++d)
    n2 += static_cast<long>(row[d]) * row[d];
  CHECK(shells_.back().norm2 == Int(n2))
      << "packed pool vector norm differs from its shell";
  coords_.insert(coords_.end(), row, row + dim_);
  shells_.back().end = size();
}

void ShellPool::Reserve(size_t rows) {
  coords_.reserve(coords_.size() + rows * dim_);
}

void ShellPool::ShuffleShell(size_t shell_index, uint64_t seed) {
  CHECK_LT(shell_index, shells_.size()) << "shell index out of range";
  const Shell &shell = shells_[shell_index];
  if (shell.end - shell.begin < 2)
    return;
  std::mt19937_64 rng(seed);
  for (size_t i = shell.end - 1; i > shell.begin; --i) {
    std::uniform_int_distribution<size_t> pick(shell.begin, i);
    const size_t j = pick(rng);
    if (i == j)
      continue;
    for (int d = 0; d < dim_; ++d)
      std::swap(coords_[i * dim_ + d], coords_[j * dim_ + d]);
  }
}

namespace {

// Bytewise dedup key of a packed row.
std::string RowKey(const IntVec &v) {
  std::string key(v.size(), '\0');
  for (long d = 0; d < v.size(); ++d)
    key[d] = static_cast<char>(static_cast<int8_t>(v[d].get_si()));
  return key;
}

// Throttled progress for the long pool-build phases (the complete P48 minimal
// shell enumerates for hours; the user must see it moving).
class Progress {
public:
  // expected = 0 means the total is unknown (no percentage/ETA).
  Progress(std::string label, long expected)
      : label_(std::move(label)), expected_(expected),
        start_(std::chrono::steady_clock::now()), last_(start_) {}

  void Tick(long count) {
    const auto now = std::chrono::steady_clock::now();
    if (now - last_ < std::chrono::seconds(10))
      return;
    last_ = now;
    const double secs = std::chrono::duration<double>(now - start_).count();
    const double rate = count / std::max(secs, 1e-9);
    if (expected_ > 0) {
      const double eta_min = rate > 0 ? (expected_ - count) / rate / 60.0 : 0.0;
      LOG(INFO) << std::format("{}: {}/{} ({:.1f}%), {:.0f}/s, ETA {:.1f} min",
                               label_, count, expected_,
                               100.0 * count / expected_, rate, eta_min);
    } else {
      LOG(INFO) << std::format("{}: {} so far, {:.0f}/s", label_, count, rate);
    }
  }

  void Done(long count) const {
    const double secs =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start_)
            .count();
    LOG(INFO) << std::format("{}: done, {} rows in {:.0f} s", label_, count,
                             secs);
  }

private:
  std::string label_;
  long expected_ = 0;
  std::chrono::steady_clock::time_point start_;
  std::chrono::steady_clock::time_point last_;
};

// Minimal-shell cache file header (single-machine artifact; native layout).
// The whole file -- this header plus the packed rows -- is gzip-compressed.
struct ShellCacheHeader {
  char magic[8] = {};      // "APOOLv1\0"
  uint64_t basis_hash = 0; // AmbientGramHash of the ambient basis
  int64_t norm2 = 0;       // scaled squared norm of every row
  int64_t dim = 0;
  int64_t rows = 0;
};
constexpr char kShellCacheMagic[8] = {'A', 'P', 'O', 'O', 'L', 'v', '1', '\0'};

} // namespace

std::string ShellCachePath(const std::string &cache_dir,
                           const std::string &ambient_name) {
  return cache_dir + "/" + ambient_name + "-minshell.pool";
}

void SaveShellCache(const std::string &path, uint64_t basis_hash,
                    const ShellPool &pool) {
  LOG(INFO) << "Saving " << pool.size() << " vectors to " << path;
  CHECK_EQ(pool.shells().size(), 1u)
      << "SaveShellCache expects a pool holding exactly the minimal shell";
  const ShellPool::Shell &sh = pool.shells()[0];
  ShellCacheHeader h{};
  std::memcpy(h.magic, kShellCacheMagic, sizeof(h.magic));
  h.basis_hash = basis_hash;
  CHECK(sh.norm2.fits_slong_p());
  h.norm2 = sh.norm2.get_si();
  h.dim = pool.dim();
  h.rows = static_cast<int64_t>(sh.end - sh.begin);

  std::filesystem::create_directories(
      std::filesystem::path(path).parent_path());
  const std::string tmp = path + ".tmp";
  {
    namespace io = boost::iostreams;
    std::ofstream file(tmp, std::ios::binary | std::ios::trunc);
    CHECK(file) << "cannot open " << tmp << " for writing";
    io::filtering_ostream out;
    out.push(io::gzip_compressor());
    out.push(file); // held by reference; reset()/dtor flush but do not close it
    out.write(reinterpret_cast<const char *>(&h), sizeof(h));
    out.write(reinterpret_cast<const char *>(pool.PackedRow(sh.begin)),
              static_cast<std::streamsize>(h.rows * h.dim));
    out.reset(); // flush the gzip trailer into `file`
    CHECK(file) << "short write to " << tmp;
  }
  std::filesystem::rename(tmp, path); // atomic publish
  LOG(INFO) << "Saved";
}

ShellPool LoadShellCache(const std::string &path, uint64_t basis_hash,
                         const Int &norm2, long expected_rows, int dim) {
  CHECK(std::filesystem::exists(path))
      << "minimal-shell cache missing: " << path
      << " -- build it once with `bazel run --config=opt "
         "//sphere_packing/cli:build_pool_cache_main -- --ambient=<name>` "
         "(hours; "
         "every later run loads it in seconds)";
  LOG(INFO) << "Loading " << expected_rows << " vectors from cache " << path;
  namespace io = boost::iostreams;
  std::ifstream file(path, std::ios::binary);
  CHECK(file) << "cannot open pool cache " << path;
  io::filtering_istream in;
  in.push(io::gzip_decompressor());
  in.push(file);
  ShellCacheHeader h{};
  in.read(reinterpret_cast<char *>(&h), sizeof(h));
  CHECK(in) << "pool cache truncated: " << path;
  CHECK_EQ(std::memcmp(h.magic, kShellCacheMagic, sizeof(h.magic)), 0)
      << "not a pool cache: " << path;
  CHECK_EQ(h.basis_hash, basis_hash)
      << "pool cache built for a different ambient basis: " << path;
  CHECK_EQ(h.dim, dim) << "pool cache dimension mismatch: " << path;
  CHECK_GT(h.dim, 0);
  CHECK_GE(h.rows, 0);
  CHECK(Int(h.norm2) == norm2) << "pool cache norm mismatch: " << path;
  if (expected_rows > 0)
    CHECK_EQ(h.rows, expected_rows)
        << "pool cache row count mismatch: " << path;

  ShellPool pool(dim);
  pool.BeginShell(norm2);
  pool.Reserve(h.rows);
  constexpr int64_t kChunkRows = 1 << 18;
  std::vector<int8_t> buf(static_cast<size_t>(kChunkRows * h.dim));
  int64_t remaining = h.rows;
  while (remaining > 0) {
    const int64_t batch = std::min(remaining, kChunkRows);
    in.read(reinterpret_cast<char *>(buf.data()),
            static_cast<std::streamsize>(batch * h.dim));
    CHECK(in) << "pool cache truncated: " << path;
    for (int64_t r = 0; r < batch; ++r)
      pool.AddPacked(buf.data() + r * h.dim); // exact per-row norm CHECK
    remaining -= batch;
  }
  CHECK_EQ(in.peek(), std::char_traits<char>::eof())
      << "pool cache has trailing decompressed data: " << path;
  CHECK(in.eof()) << "pool cache read error: " << path;
  LOG(INFO) << "Loaded";
  return pool;
}

void ValidateMinimalShell(const ShellPool &pool,
                          const lattices::Ambient &ambient) {
  CHECK(ambient.basis != nullptr);
  const int n = pool.dim();
  CHECK_GT(n, 0);
  CHECK_EQ(ambient.basis->Rows(), n);
  CHECK_EQ(ambient.basis->Cols(), n);
  CHECK_GT(ambient.num_minimal_vectors, 0);
  CHECK_EQ(pool.size(), static_cast<size_t>(ambient.num_minimal_vectors));
  CHECK_LE(pool.size(), std::numeric_limits<uint32_t>::max());
  CHECK_EQ(pool.shells().size(), 1u);
  CHECK_EQ(pool.shells()[0].begin, 0u);
  CHECK_EQ(pool.shells()[0].end, pool.size());
  const Int norm2 = lattices::ScaledMinNorm(ambient);
  CHECK(pool.shells()[0].norm2 == norm2);
  CHECK(norm2.fits_slong_p());

  // H is a canonical integer basis of the SAME row lattice. Its triangular
  // inverse usually gives much sparser congruences than the reduced basis.
  const IntMat h = linalg::HermiteBasis(*ambient.basis);
  const RatMat inv = linalg::RationalInverse(h);
  struct Congruence {
    int64_t modulus;
    std::vector<std::pair<int, int64_t>> terms;
  };
  std::vector<Congruence> checks;
  for (int j = 0; j < n; ++j) {
    Int den(1);
    for (int i = 0; i < n; ++i) {
      const Int d = inv(i, j).get_den();
      fmpz_lcm(den.raw(), den.raw(), d.raw()); // den = lcm(den, denominator)
    }
    if (den == 1)
      continue; // this coordinate is integral for every integer x
    CHECK(den.fits_slong_p()) << "membership modulus exceeds int64";
    Congruence c{den.get_si(), {}};
    Int absolute_sum(0);
    for (int i = 0; i < n; ++i) {
      const Rat value = inv(i, j) * Rat(den);
      CHECK(value.get_den() == 1);
      Int a = value.get_num();
      fmpz_mod(a.raw(), a.raw(), den.raw()); // a = residue modulo den
      if (2 * a > den)
        a -= den; // centered residues reduce the exact dot-product bound
      absolute_sum += abs(a);
      if (a != 0)
        c.terms.emplace_back(i, a.get_si());
    }
    CHECK(128 * absolute_sum <= Int(std::numeric_limits<int64_t>::max()))
        << "membership dot product exceeds int64";
    checks.push_back(std::move(c));
  }
  LOG(INFO) << ambient.name << ": validating " << pool.size()
            << " shell rows using " << checks.size()
            << " exact membership congruences";
  // Every row is checked independently on TBB's default thread pool; a CHECK
  // failure inside a task aborts the process, so no result needs collecting.
  const Progress progress(ambient.name + " shell membership", pool.size());
  const long expected_norm = norm2.get_si();
  tbb::parallel_for(
      tbb::blocked_range<size_t>(0, pool.size()),
      [&](const tbb::blocked_range<size_t> &range) {
        for (size_t r = range.begin(); r < range.end(); ++r) {
          const int8_t *row = pool.PackedRow(r);
          int64_t norm = 0;
          for (int i = 0; i < n; ++i)
            norm += int64_t(row[i]) * row[i]; // <= n*128^2, exact in int64
          CHECK_EQ(norm, expected_norm) << "wrong shell norm at row " << r;
          for (const Congruence &c : checks) {
            int64_t dot = 0;
            for (const auto &[i, a] : c.terms)
              dot += int64_t(row[i]) * a; // bounded above before the loop
            CHECK_EQ(dot % c.modulus, 0)
                << "shell row " << r << " is not in the ambient lattice";
          }
        }
      });
  progress.Done(pool.size());

  LOG(INFO) << ambient.name
            << ": sorting shell row indices for exact distinctness";
  std::vector<uint32_t> order(pool.size());
  std::iota(order.begin(), order.end(), uint32_t{0});
  std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
    return std::memcmp(pool.PackedRow(a), pool.PackedRow(b), n) < 0;
  });
  for (size_t i = 1; i < order.size(); ++i)
    CHECK_NE(
        std::memcmp(pool.PackedRow(order[i - 1]), pool.PackedRow(order[i]), n),
        0)
        << "duplicate shell rows " << order[i - 1] << " and " << order[i];
  LOG(INFO) << ambient.name << ": CERTIFIED COMPLETE SHELL (" << pool.size()
            << " distinct ambient vectors of norm " << ambient.mu
            << "; published minimum and shell size assumed)";
}

ShellPool BuildShellPool(const lattices::Ambient &ambient,
                         const ShellPoolOptions &opts) {
  const long n = ambient.basis->Rows();
  ShellPool pool(static_cast<int>(n));

  std::vector<long> norms = opts.shell_norms;
  if (norms.empty())
    norms = (ambient.name == "Leech") ? std::vector<long>{4, 6, 8}
                                      : std::vector<long>{6, 8, 10};
  const Rat mu = ambient.mu;
  CHECK(Rat(norms[0]) == mu)
      << "the first pool shell must be the minimal norm mu";

  // --- minimal shell ---
  const Int mu_s = Int(norms[0]) * ambient.scale; // scaled minimal norm
  pool.BeginShell(mu_s);
  std::mt19937_64 rng(opts.seed);
  if (ambient.name == "Leech") {
    const std::vector<IntVec> &all = lattices::LeechMinimalVectors();
    const size_t cap = // 0 = no cap
        opts.min_shell_cap == 0 ? all.size() : opts.min_shell_cap;
    if (cap >= all.size()) {
      for (const IntVec &v : all)
        pool.Add(v);
    } else {
      // Capped: sample without replacement from the cached full shell.
      std::vector<size_t> idx(all.size());
      for (size_t i = 0; i < idx.size(); ++i)
        idx[i] = i;
      std::shuffle(idx.begin(), idx.end(), rng);
      for (size_t i = 0; i < cap; ++i)
        pool.Add(all[idx[i]]);
    }
    LOG(INFO) << "Leech minimal shell: " << pool.size() << " vectors";
  } else {
    // P48: stream the enumeration directly into the packed pool (the full
    // shell is 52.4M rows = 2.5 GB packed -- fine in memory, but far too many
    // for a std::vector<IntVec> intermediate). A cap below the shell size
    // harvests a prefix closed under negation; no cap (0) or one covering
    // the whole shell enumerates it
    // completely, CHECKs the count, and uses the disk cache.
    const size_t cap = opts.min_shell_cap;
    const long expected = ambient.num_minimal_vectors;
    const bool want_full =
        cap == 0 || (expected > 0 && cap >= static_cast<size_t>(expected));
    const uint64_t basis_hash = lattices::AmbientGramHash(*ambient.basis);
    const std::string cache_path =
        (want_full && !opts.cache_dir.empty())
            ? ShellCachePath(opts.cache_dir, ambient.name)
            : "";

    if (!cache_path.empty() && std::filesystem::exists(cache_path)) {
      // Replaces `pool` (whose minimal shell is still empty) wholesale.
      pool = LoadShellCache(cache_path, basis_hash, mu_s, expected,
                            static_cast<int>(n));
    } else {
      // Nothing to load: enumerating costs hours, so only the binary that
      // exists to populate the cache is allowed to get here.
      CHECK(!opts.require_cache)
          << ambient.name << ": minimal-shell cache missing"
          << (cache_path.empty()
                  ? std::string(" (no cache directory configured)")
                  : " at " + cache_path)
          << " -- build it once with `bazel run --config=opt "
             "//sphere_packing/cli:build_pool_cache_main -- --ambient="
          << ambient.name << "` (hours; every later run loads it in seconds)";
      // Expected row count for the progress line: the ambient lattice's kissing
      // number (its minimal-shell size) when enumerating the complete shell,
      // else the requested cap.
      const long goal = want_full ? expected : static_cast<long>(cap);
      Progress progress(std::format("{} minimal shell (norm {})", ambient.name,
                                    mu_s.get_str()),
                        goal);
      size_t rows = 0;
      const bool complete = linalg::VisitShortVectors(
          *ambient.basis, mu_s, /*one_per_pair=*/true, [&](const IntVec &v) {
            pool.Add(v);
            IntVec neg(v.size());
            _fmpz_vec_neg(neg.data(), v.data(), v.size()); // neg = -v
            pool.Add(neg);
            rows += 2;
            progress.Tick(static_cast<long>(rows));
            return cap == 0 || rows < cap;
          });
      progress.Done(static_cast<long>(rows));
      if (complete) {
        // The tree was searched out: the shell is complete, so its size must
        // be the ambient lattice's known kissing number (its minimal-shell
        // size, unrelated to any packing kissing record) -- a free integrity
        // check of both the lattice and the enumerator.
        if (expected > 0)
          CHECK_EQ(static_cast<long>(rows), expected)
              << ambient.name
              << ": complete minimal shell disagrees with the kissing number";
        if (!cache_path.empty())
          SaveShellCache(cache_path, basis_hash, pool);
      }
    }
  }
  const size_t min_begin = pool.shells()[0].begin;
  const size_t min_end = pool.shells()[0].end;
  CHECK_GT(min_end, min_begin) << "empty minimal shell";

  // --- deeper shells: sums of minimal-vector pairs ---
  for (size_t si = 1; si < norms.size(); ++si) {
    const Int target = Int(norms[si]) * ambient.scale;
    pool.BeginShell(target);
    // |v+w|^2 = 2 mu_s + 2 <v,w>  =>  <v,w> = (target - 2 mu_s) / 2.
    const Int ip2 = target - 2 * mu_s;
    CHECK(ip2 % 2 == 0) << "shell norm not reachable as a minimal-vector sum";
    const Int ip = ip2 / 2;

    // Sample the pair-sums in parallel: the attempt budget is a parallel_for
    // range that TBB splits over its default thread pool; each chunk draws
    // random minimal-vector pairs from its own RNG stream and keeps the ones
    // whose inner product lands on the target norm, sharing an atomic
    // accepted count (capped at cap_per_shell; a chunk that finds the cap
    // full returns at once) and a concurrent dedup set. Chunks only read the
    // minimal shell -- which no longer changes -- through the const pool.Get;
    // the accepted sums are collected per thread and merged into the pool
    // single-threaded after the parallel_for returns, so no ShellPool
    // mutation ever races a Get (an Add can reallocate coords_). This makes
    // the sampled shell nondeterministic across runs, which is fine for a
    // Monte-Carlo sampler; every kept vector still has its exact scaled norm
    // CHECKed by Add.
    const long attempts =
        opts.attempts_per_vector * static_cast<long>(opts.cap_per_shell);
    std::atomic<size_t> added{0};
    boost::concurrent_flat_set<std::string> seen;
    tbb::enumerable_thread_specific<std::vector<IntVec>> thread_sums;
    Progress progress(std::format("{} sampled shell (norm {})", ambient.name,
                                  target.get_str()),
                      static_cast<long>(opts.cap_per_shell));
    std::mutex progress_mu; // Tick is not thread-safe: whoever gets it ticks
    tbb::parallel_for(
        tbb::blocked_range<long>(0, attempts),
        [&](const tbb::blocked_range<long> &chunk) {
          // A distinct RNG stream per (shell, chunk start); the master rng
          // stays single-threaded (it still drives the minimal-shell sampling
          // above).
          std::mt19937_64 trng(opts.seed + 0x9E3779B97F4A7C15ull * (si + 1) +
                               0xD1B54A32D192ED03ull *
                                   (static_cast<uint64_t>(chunk.begin()) + 1));
          std::uniform_int_distribution<size_t> pick(min_begin, min_end - 1);
          std::vector<IntVec> &out = thread_sums.local();
          for (long a = chunk.begin(); a < chunk.end(); ++a) {
            if (added.load(std::memory_order_relaxed) >= opts.cap_per_shell)
              return;
            const IntVec v = pool.Get(pick(trng));
            const IntVec w = pool.Get(pick(trng));
            if (std::unique_lock<std::mutex> lock(progress_mu,
                                                  std::try_to_lock);
                lock.owns_lock())
              progress.Tick(
                  static_cast<long>(added.load(std::memory_order_relaxed)));
            if (Dot(v, w) != ip)
              continue;
            IntVec sum(v.size());
            _fmpz_vec_add(sum.data(), v.data(), w.data(),
                          v.size()); // sum = v + w
            const std::string key = RowKey(sum);
            if (!seen.insert(key))
              continue;
            // Claim a slot; undo and stop if the cap filled under us.
            if (added.fetch_add(1, std::memory_order_relaxed) >=
                opts.cap_per_shell) {
              added.fetch_sub(1, std::memory_order_relaxed);
              return;
            }
            out.push_back(std::move(sum));
          }
        });
    for (const std::vector<IntVec> &out : thread_sums)
      for (const IntVec &sum : out)
        pool.Add(sum); // exact per-row norm CHECK; appends to the target shell
    const size_t added_total = added.load(std::memory_order_relaxed);
    progress.Done(static_cast<long>(added_total));
    LOG_IF(WARNING, added_total < opts.cap_per_shell / 4)
        << ambient.name << " shell " << norms[si] << ": sampled only "
        << added_total << " vectors";
  }
  return pool;
}

} // namespace antipode::search
