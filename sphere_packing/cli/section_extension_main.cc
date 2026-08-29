// Sections of P48 that EXTEND a closed-form base section K0 by minimal
// vectors with a nonzero K0-component -- the family that produced the
// dimension 39 and 38 records (base sqrt(3)E8), generalized to any base.
//
// Let K0 be a saturated section (k0 x 48) with actual Gram G, and v a minimal
// vector with projection p onto span(K0). Since K0 is saturated and P48
// unimodular, p ranges over the dual K0* as v ranges over P48, and for
// K = K0 + Zv the Schur complement gives
//   det K = det G * (6 - |p|^2),
// so a LARGER projection means a SMALLER determinant (Dorofeev's
// sqrt(3)(E8 + A1) is p = 0). With m extension vectors, det K = det G *
// det N, N the Gram of their components orthogonal to span(K0). All
// quantities are exact: with D = det G, D |p|^2 = y^T adj(G) y and
// D <u_perp, w_perp> = D <u,w> - y_u^T adj(G) y_w are integers, y_j = <v, k_j>.
//
// One sweep of the complete minimal shell histograms D|p|^2 (the projection
// classes) and keeps the vectors of the --keep_classes largest classes; then
// level m ranks extensions by det(D N) (int128 Bareiss): level 2 pairs
// --anchors top-class vectors with every kept vector, later levels extend the
// --carry best candidates (at most --per_det per determinant) by every kept
// vector, in --threads threads. The --exact best per level are saturated
// (Lambda cap span, which can only lower det), re-verified by BuildPacking,
// run through the cluster engine, and the best gets a certificate per
// dimension in --cert_dir (hash-named). Record verdicts are exact.
//
//   bazel-bin/sphere_packing/cli/section_extension_main --ambient=P48p
//   --base=E7
#include "sphere_packing/base/exact.h"
#include "sphere_packing/base/published_records.h"
#include "sphere_packing/cli/emit_packing.h"
#include "sphere_packing/cli/logging.h"
#include "sphere_packing/core/certificate.h"
#include "sphere_packing/core/cs82_cor8.h"
#include "sphere_packing/core/chain_sections.h"
#include "sphere_packing/core/packing.h"
#include "sphere_packing/core/section_spec.h"
#include "sphere_packing/lattices/ambients.h"
#include "sphere_packing/lattices/leech.h"
#include "sphere_packing/lattices/p48pq.h"
#include "sphere_packing/linalg/linalg.h"
#include "sphere_packing/linalg/saturation.h"
#include "sphere_packing/search/cluster_engine.h"
#include "sphere_packing/search/contacts.h"
#include "sphere_packing/search/shell_pool.h"

#include "absl/flags/flag.h"
#include "absl/flags/parse.h"
#include "absl/flags/usage.h"
#include "absl/log/check.h"
#include "absl/log/log.h"

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <filesystem>
#include <format>
#include <map>
#include <mutex>
#include <optional>
#include <random>
#include <set>
#include <string>
#include <thread>
#include <vector>

ABSL_FLAG(std::string, ambient, "P48p",
          "Ambient lattice: P48p|P48q|P48n|Leech.");
ABSL_FLAG(std::string, base, "E8",
          "Base section: E6|E7|E8 (the chain's K6, K7, K8 in "
          "P48p/P48q/P48n, the octad section in Leech) or "
          "A<k>|D<k>|S<k> (Cor. 8 chains, P48p only).");
ABSL_FLAG(std::string, pool_cache_dir, "packings_out/pool_cache",
          "Directory of the packed minimal-shell disk cache.");
ABSL_FLAG(int32_t, keep_classes, 2,
          "Keep the vectors of this many projection classes, largest "
          "projection (smallest |v_perp|^2) first.");
ABSL_FLAG(int32_t, skip_classes, 0,
          "Skip this many largest-projection classes first (e.g. 1 for the "
          "E7/E6 bases forbids the vectors completing them to sqrt(3)E8/E7, "
          "so the search explores other paths).");
ABSL_FLAG(int64_t, max_keep, 4000000,
          "Reservoir cap on the vectors kept per class (0 = all).");
ABSL_FLAG(int32_t, max_extra, 4,
          "Extend the base by up to this many minimal vectors.");
ABSL_FLAG(int32_t, max_k, 14, "Stop once the section rank k exceeds this.");
ABSL_FLAG(int64_t, anchors, 200,
          "Level-2 anchors: the first this many kept vectors of the top "
          "class are paired with EVERY kept vector (0 = all kept vectors).");
ABSL_FLAG(int64_t, carry, 40,
          "Candidates carried from each level to the next.");
ABSL_FLAG(int64_t, per_det, 2,
          "At most this many carried candidates share a determinant.");
ABSL_FLAG(int64_t, exact, 4,
          "Best-ranked candidates per level that are saturated and verified "
          "exactly.");
ABSL_FLAG(int32_t, threads, 0, "Worker threads (0 = hardware concurrency).");
ABSL_FLAG(std::string, cluster_beta_cap, "1",
          "Exact beta cap (p or p/q, actual units) of the cluster pass over "
          "each best section; the engine's own default is mu/2 = 3.");
ABSL_FLAG(int64_t, cluster_max_points, 16000,
          "MaximizeCluster dual-point cap (memory); 0 = unlimited.");
ABSL_FLAG(bool, kissing, true,
          "Count the exact kissing number of each best packing (one more "
          "sweep of the shell) and record it in its certificate.");
ABSL_FLAG(std::string, cert_dir, "packings_out/runs",
          "Directory the best certificate per dimension is written to.");

namespace antipode::cli {
namespace {

constexpr int kN = 48; // maximum ambient dimension (P48*; Leech uses 24)
constexpr int kMaxK0 = 16;
using i128 = __int128;

std::string I128Str(i128 v) {
  if (v == 0)
    return "0";
  const bool neg = v < 0;
  if (neg)
    v = -v;
  std::string s;
  while (v > 0) {
    s.push_back('0' + static_cast<int>(v % 10));
    v /= 10;
  }
  if (neg)
    s.push_back('-');
  std::reverse(s.begin(), s.end());
  return s;
}

// A kept minimal vector with its base data: y_j = <v, k_j> (actual),
// ay = adj(G) y (so D |p|^2 = y . ay and (e_u, e_w)-like terms are y_u . ay_w),
// and T = D |v_perp|^2 = mu*D - y.ay.
struct Kept {
  int8_t v[kN];
  int16_t y[kMaxK0];
  int64_t ay[kMaxK0];
  int64_t t = 0;
};

struct Base {
  IntMat basis; // k0 x n
  int k0 = 0;
  int n = 0;         // ambient dimension
  int64_t mu = 0;    // ambient minimal norm (actual)
  int64_t scale = 0; // ambient scale: <x,y>_actual = Dot(x,y) / scale
  int64_t d = 0;     // det G
  std::vector<std::vector<int64_t>> krows;
  std::vector<std::vector<int64_t>> adj;
};

// D * <u_perp, w_perp> = D <u,w> - y_u . ay_w.
inline int64_t PerpDotD(const Kept &a, const Kept &b, const Base &base) {
  int64_t dot = 0;
  for (int d = 0; d < base.n; ++d)
    dot += static_cast<int64_t>(a.v[d]) * b.v[d]; // scaled <a,b>
  int64_t ee = 0;
  for (int i = 0; i < base.k0; ++i)
    ee += static_cast<int64_t>(a.y[i]) * b.ay[i];
  return base.d * (dot / base.scale) - ee;
}

IntVec ToIntVec(const Kept &s, const Base &base) {
  IntVec v(base.n);
  for (int d = 0; d < base.n; ++d)
    v.Set(d, static_cast<long>(s.v[d]));
  return v;
}

// The complete minimal shell as packed int8 rows: the disk cache for the P48
// ambients, the built-in minimal vectors for Leech (which needs no cache).
struct ShellRows {
  const search::ShellPool *pool = nullptr; // P48*: rows [begin, begin + rows)
  size_t begin = 0;
  std::vector<int8_t> packed; // Leech: rows * n entries
  int n = 0;
  size_t rows = 0;
  const int8_t *Row(size_t i) const {
    return pool != nullptr ? pool->PackedRow(begin + i) : packed.data() + i * n;
  }
};

// det of a small integer matrix by fraction-free (Bareiss) elimination.
i128 DetI128(std::vector<std::vector<i128>> a) {
  const int m = a.size();
  i128 prev = 1;
  i128 sign = 1;
  for (int k = 0; k < m - 1; ++k) {
    if (a[k][k] == 0) {
      int sw = -1;
      for (int i = k + 1; i < m; ++i)
        if (a[i][k] != 0) {
          sw = i;
          break;
        }
      if (sw < 0)
        return 0;
      std::swap(a[k], a[sw]);
      sign = -sign;
    }
    for (int i = k + 1; i < m; ++i)
      for (int j = k + 1; j < m; ++j)
        a[i][j] = (a[i][j] * a[k][k] - a[i][k] * a[k][j]) / prev;
    prev = a[k][k];
  }
  return sign * a[m - 1][m - 1];
}

struct Candidate {
  std::vector<int> idx; // indices into the kept vectors, ascending
  i128 det_dn = 0;      // det(D N) -- smaller is denser
};

// Sort by det, keep at most per_det per determinant and carry in total, and
// drop duplicate index sets.
void Shrink(std::vector<Candidate> &level, long carry, long per_det) {
  std::sort(level.begin(), level.end(),
            [](const Candidate &a, const Candidate &b) {
              return a.det_dn != b.det_dn ? a.det_dn < b.det_dn : a.idx < b.idx;
            });
  std::vector<Candidate> out;
  long same = 0;
  for (const Candidate &c : level) {
    if (!out.empty() && out.back().idx == c.idx)
      continue;
    if (!out.empty() && out.back().det_dn == c.det_dn) {
      if (same >= per_det)
        continue;
      ++same;
    } else {
      same = 1;
    }
    out.push_back(c);
    if (static_cast<long>(out.size()) >= carry)
      break;
  }
  level = std::move(out);
}

// Extends every base candidate by every kept vector, keeping the best
// (carry, per_det) per base, in parallel over the bases.
std::vector<Candidate> ExtendAll(const std::vector<Candidate> &bases,
                                 const std::vector<Kept> &kept,
                                 const Base &base, long carry, long per_det,
                                 int threads, std::map<int64_t, long> *xhist) {
  const int n_kept = kept.size();
  std::vector<Candidate> all;
  std::mutex mu;
  std::atomic<size_t> next{0};
  auto worker = [&]() {
    std::vector<Candidate> local;
    std::map<int64_t, long> lhist;
    for (size_t b; (b = next++) < bases.size();) {
      const Candidate &c = bases[b];
      const int m = c.idx.size() + 1;
      // Gram of D N for the base rows, extended by one row/col per vector.
      std::vector<std::vector<i128>> g(m, std::vector<i128>(m));
      for (int a = 0; a < m - 1; ++a)
        for (int bb = 0; bb < m - 1; ++bb)
          g[a][bb] = (a == bb)
                         ? kept[c.idx[a]].t
                         : PerpDotD(kept[c.idx[a]], kept[c.idx[bb]], base);
      std::vector<Candidate> mine;
      for (int i = 0; i < n_kept; ++i) {
        if (std::binary_search(c.idx.begin(), c.idx.end(), i))
          continue;
        for (int a = 0; a < m - 1; ++a) {
          const int64_t x = PerpDotD(kept[c.idx[a]], kept[i], base);
          g[a][m - 1] = g[m - 1][a] = x;
          if (xhist != nullptr && m == 2)
            ++lhist[x];
        }
        g[m - 1][m - 1] = kept[i].t;
        const i128 det = DetI128(g);
        if (det <= 0)
          continue; // dependent (in the span)
        std::vector<int> idx = c.idx;
        idx.insert(std::upper_bound(idx.begin(), idx.end(), i), i);
        mine.push_back({idx, det});
        if (mine.size() > 4096) // keep the per-base buffer bounded
          Shrink(mine, carry, per_det);
      }
      Shrink(mine, carry, per_det);
      local.insert(local.end(), mine.begin(), mine.end());
    }
    std::lock_guard<std::mutex> lock(mu);
    all.insert(all.end(), local.begin(), local.end());
    if (xhist != nullptr)
      for (const auto &[x, cnt] : lhist)
        (*xhist)[x] += cnt;
  };
  std::vector<std::thread> pool;
  for (int t = 0; t < threads; ++t)
    pool.emplace_back(worker);
  for (std::thread &t : pool)
    t.join();
  Shrink(all, carry, per_det);
  return all;
}

IntMat BaseBasis(const lattices::Ambient &amb, const std::string &name) {
  if (amb.name == "Leech") {
    const int k = core::ChainRank(name);
    CHECK(6 <= k && k <= 8)
        << "--ambient=Leech supports --base=E6|E7|E8, got " << name;
    return IntMat::FromRows(lattices::LeechSqrt2ERows(k));
  }
  const lattices::P48Lattice p48{amb.name, *amb.basis, amb.scale};
  if (const int k = core::ChainRank(name); k != 0) {
    CHECK(6 <= k && k <= 8) << "--base=" << name
                            << " is not a closed-form section; K9 and K10 are "
                               "outputs of this search, not inputs";
    return core::ChainBasis(core::BuildChainSeed(p48), k);
  }
  CHECK_EQ(amb.name, "P48p") << "Cor. 8 bases exist only in P48p";
  CHECK(name.size() >= 2) << "--base must be E6|E7|E8|A<k>|D<k>|S<k>";
  const int k = std::stoi(name.substr(1));
  switch (name[0]) {
  case 'A':
    return core::Cs82Cor8AnBasis(k);
  case 'D':
    return core::Cs82Cor8DnBasis(k);
  case 'S':
    return core::Cs82Cor8SnBasis(k);
  default:
    LOG(FATAL) << "--base must be E6|E7|E8|A<k>|D<k>|S<k>, got " << name;
  }
}

struct Found {
  core::PackingSpec spec;
  core::Packing packing;
};

} // namespace
} // namespace antipode::cli

int main(int argc, char **argv) {
  absl::SetProgramUsageMessage(
      "section_extension_main [--ambient=P48p|P48q|P48n|Leech] "
      "[--base=E8|E7|E6|...]: "
      "extend a base section by minimal vectors with nonzero component.");
  const std::vector<char *> args = absl::ParseCommandLine(argc, argv);
  const antipode::cli::ScopedLogging logging(argv[0]);
  CHECK_EQ(args.size(), size_t{1});
  using namespace antipode;      // NOLINT(build/namespaces)
  using namespace antipode::cli; // NOLINT(build/namespaces)

  const std::string ambient = absl::GetFlag(FLAGS_ambient);
  const lattices::Ambient &amb = lattices::GetAmbient(ambient);
  int threads = absl::GetFlag(FLAGS_threads);
  if (threads <= 0)
    threads = std::max(1u, std::thread::hardware_concurrency());

  Base base;
  base.basis = BaseBasis(amb, absl::GetFlag(FLAGS_base));
  base.k0 = base.basis.Rows();
  base.n = static_cast<int>(base.basis.Cols());
  CHECK_LE(base.k0, kMaxK0);
  CHECK_LE(base.n, kN);
  CHECK(amb.scale.fits_slong_p());
  base.scale = amb.scale.get_si();
  CHECK_EQ(amb.mu.get_den(), Int(1)) << "integral minimal norm expected";
  base.mu = amb.mu.get_num().get_si();
  const IntMat gram = linalg::ActualGram(base.basis, amb.scale);
  const Int det_g = linalg::Det(gram);
  CHECK(det_g.fits_slong_p());
  base.d = det_g.get_si();
  const IntMat adj = linalg::Adjugate(gram);
  base.adj.assign(base.k0, std::vector<int64_t>(base.k0));
  for (int i = 0; i < base.k0; ++i)
    for (int j = 0; j < base.k0; ++j) {
      CHECK(adj(i, j).fits_slong_p());
      base.adj[i][j] = adj(i, j).get_si();
    }
  base.krows.assign(base.k0, std::vector<int64_t>(base.n));
  for (int j = 0; j < base.k0; ++j)
    for (int d = 0; d < base.n; ++d)
      base.krows[j][d] = fmpz_get_si(base.basis.Entry(j, d));
  LOG(INFO) << std::format("{}: base {} (k0 = {}, det G = {}), {} threads",
                           ambient, absl::GetFlag(FLAGS_base), base.k0, base.d,
                           threads);

  // Sweep the shell: projection class = D |p|^2 = y^T adj y.
  const Int mu_scaled = lattices::ScaledMinNorm(amb);
  ShellRows shell;
  shell.n = base.n;
  std::optional<search::ShellPool> pool;
  if (amb.name == "Leech") {
    // Leech's 196560 minimal vectors are built into the binary.
    const std::vector<IntVec> &mins = lattices::LeechMinimalVectors();
    CHECK_EQ(static_cast<long>(mins.size()), amb.num_minimal_vectors);
    shell.packed.resize(mins.size() * base.n);
    for (size_t i = 0; i < mins.size(); ++i) {
      CHECK_EQ(Norm2(mins[i]), mu_scaled);
      for (int d = 0; d < base.n; ++d) {
        const long e = fmpz_get_si(mins[i].at(d));
        CHECK(std::abs(e) <= 127) << "minimal vector does not fit int8";
        shell.packed[i * base.n + d] = static_cast<int8_t>(e);
      }
    }
    shell.rows = mins.size();
  } else {
    pool = search::LoadShellCache(
        search::ShellCachePath(absl::GetFlag(FLAGS_pool_cache_dir), amb.name),
        lattices::AmbientGramHash(*amb.basis), mu_scaled,
        amb.num_minimal_vectors, base.n);
    const search::ShellPool::Shell &sh = pool->shells()[0];
    CHECK_EQ(static_cast<long>(sh.end - sh.begin), amb.num_minimal_vectors);
    shell.pool = &*pool;
    shell.begin = sh.begin;
    shell.rows = sh.end - sh.begin;
  }
  std::map<int64_t, long> hist; // D|p|^2 -> count
  {
    std::vector<int64_t> y(base.k0);
    for (size_t i = 0; i < shell.rows; ++i) {
      const int8_t *row = shell.Row(i);
      int64_t p = 0;
      for (int j = 0; j < base.k0; ++j) {
        int64_t acc = 0;
        for (int d = 0; d < base.n; ++d)
          acc += base.krows[j][d] * row[d]; // scaled <v, k_j>
        CHECK_EQ(acc % base.scale, 0);
        y[j] = acc / base.scale;
      }
      for (int a = 0; a < base.k0; ++a)
        for (int b = 0; b < base.k0; ++b)
          p += y[a] * base.adj[a][b] * y[b];
      ++hist[p];
    }
  }
  LOG(INFO) << std::format(
      "projection classes over the {} minimal vectors (|p|^2 = P/{}):",
      amb.num_minimal_vectors, base.d);
  std::vector<int64_t> classes; // by |p|^2 descending
  for (auto it = hist.rbegin(); it != hist.rend(); ++it) {
    LOG(INFO) << std::format(
        "  P = {:>6}  |p|^2 = {:>7}  |v_perp|^2 = {:>7}  "
        "count {}",
        it->first, Rat(it->first, base.d).get_str(),
        Rat(base.mu * base.d - it->first, base.d).get_str(), it->second);
    if (base.mu * base.d - it->first > 0) // exclude span(K0) itself
      classes.push_back(it->first);
  }
  const int skip_classes = absl::GetFlag(FLAGS_skip_classes);
  if (static_cast<int>(classes.size()) > skip_classes)
    classes.erase(classes.begin(), classes.begin() + skip_classes);
  else
    classes.clear();
  const int keep_classes = absl::GetFlag(FLAGS_keep_classes);
  if (static_cast<int>(classes.size()) > keep_classes)
    classes.resize(keep_classes);
  std::set<int64_t> keep_set(classes.begin(), classes.end());

  // Second pass: keep the vectors of the chosen classes (reservoir per class).
  const long max_keep = absl::GetFlag(FLAGS_max_keep);
  std::map<int64_t, std::vector<Kept>> by_class;
  std::map<int64_t, long> seen;
  std::mt19937_64 rng(20260825);
  {
    std::vector<int64_t> y(base.k0);
    for (size_t i = 0; i < shell.rows; ++i) {
      const int8_t *row = shell.Row(i);
      int64_t p = 0;
      for (int j = 0; j < base.k0; ++j) {
        int64_t acc = 0;
        for (int d = 0; d < base.n; ++d)
          acc += base.krows[j][d] * row[d];
        y[j] = acc / base.scale;
      }
      for (int a = 0; a < base.k0; ++a)
        for (int b = 0; b < base.k0; ++b)
          p += y[a] * base.adj[a][b] * y[b];
      if (!keep_set.count(p))
        continue;
      std::vector<Kept> &res = by_class[p];
      const long n = ++seen[p];
      long slot = -1;
      if (max_keep == 0 || static_cast<long>(res.size()) < max_keep) {
        res.emplace_back();
        slot = res.size() - 1;
      } else {
        const long r = static_cast<long>(rng() % static_cast<uint64_t>(n));
        if (r < max_keep)
          slot = r;
      }
      if (slot < 0)
        continue;
      Kept &s = res[slot];
      std::fill(std::begin(s.v), std::end(s.v), int8_t{0});
      for (int d = 0; d < base.n; ++d)
        s.v[d] = row[d];
      for (int j = 0; j < base.k0; ++j) {
        CHECK(std::abs(y[j]) < 30000);
        s.y[j] = static_cast<int16_t>(y[j]);
        int64_t c = 0;
        for (int b = 0; b < base.k0; ++b)
          c += base.adj[j][b] * y[b];
        s.ay[j] = c;
      }
      s.t = base.mu * base.d - p;
    }
  }
  std::vector<Kept> kept; // best class first
  for (int64_t p : classes) {
    std::vector<Kept> &res = by_class[p];
    kept.insert(kept.end(), res.begin(), res.end());
    LOG(INFO) << std::format("  kept {} of {} vectors with |v_perp|^2 = {}",
                             res.size(), seen[p],
                             Rat(base.mu * base.d - p, base.d).get_str());
    res.clear();
  }
  const int n_kept = kept.size();
  CHECK_GT(n_kept, 0);

  const long carry = absl::GetFlag(FLAGS_carry);
  const long per_det = absl::GetFlag(FLAGS_per_det);
  const long n_exact = absl::GetFlag(FLAGS_exact);
  const long n_anchors = absl::GetFlag(FLAGS_anchors);
  const int max_extra = absl::GetFlag(FLAGS_max_extra);
  const int max_k = absl::GetFlag(FLAGS_max_k);
  linalg::LatticeSaturator saturator(*amb.basis);
  const RatMat lam_inv = linalg::RationalInverse(*amb.basis);
  std::filesystem::create_directories(absl::GetFlag(FLAGS_cert_dir));

  std::vector<Found> found;
  std::vector<Candidate> prev;
  for (int m = 1; m <= max_extra && base.k0 + m <= max_k; ++m) {
    std::vector<Candidate> level;
    if (m == 1) {
      for (int i = 0; i < n_kept; ++i)
        level.push_back({{i}, static_cast<i128>(kept[i].t)});
      Shrink(level, carry, per_det);
    } else {
      std::vector<Candidate> bases = prev;
      if (m == 2) {
        bases.clear();
        const long na =
            n_anchors == 0 ? n_kept : std::min<long>(n_anchors, n_kept);
        // Anchors: the first na kept vectors of the top class.
        for (long i = 0; i < na; ++i)
          if (kept[i].t == kept[0].t)
            bases.push_back(
                {{static_cast<int>(i)}, static_cast<i128>(kept[i].t)});
      }
      std::map<int64_t, long> xhist;
      level = ExtendAll(bases, kept, base, carry, per_det, threads,
                        m == 2 ? &xhist : nullptr);
      if (m == 2) {
        std::string xs;
        for (const auto &[x, cnt] : xhist)
          xs += std::format(" {}:{}", x, cnt);
        LOG(INFO) << "D<u_perp,w_perp> over anchor pairs:" << xs;
      }
    }
    const int k = base.k0 + m;
    const int l = kN - k;
    if (level.empty()) {
      LOG(INFO) << std::format("--- k = {} (dim {}): no candidates ---", k, l);
      break;
    }
    // Schur det K = det G * det(D N) / D^m.
    auto schur_det = [&](const Candidate &c) {
      Int d(I128Str(c.det_dn));
      d *= Int(base.d);
      return d / IPow(Int(base.d), m);
    };
    LOG(INFO) << std::format(
        "--- k = {} (dim {}): {} candidates; best Schur det K = {} ---", k, l,
        level.size(), schur_det(level[0]).get_str());
    // Every verified candidate gets a cluster pass, and the best delta^2
    // wins -- not the smallest determinant. A section of larger determinant
    // whose dual carries a bigger cluster can be denser (that is how the
    // dimension-43 record of Sun-Wang 2026 beats its determinant-optimal
    // competitor), so ranking by det alone would miss it.
    search::ClusterOptions copts;
    copts.beta_cap = Rat(absl::GetFlag(FLAGS_cluster_beta_cap));
    if (auto rec = base::RecordDelta2(l); rec.has_value())
      copts.delta2_record = *rec;
    copts.max_points = absl::GetFlag(FLAGS_cluster_max_points);
    copts.max_clique_nodes = 0;
    Int best_det;
    IntMat best_kb;
    search::ClusterResult best_cl;
    for (long c = 0; c < std::min<long>(n_exact, level.size()); ++c) {
      std::vector<IntVec> rows;
      for (int j = 0; j < base.k0; ++j)
        rows.push_back(base.basis.RowVec(j));
      for (int i : level[c].idx)
        rows.push_back(ToIntVec(kept[i], base));
      const IntMat tuple = IntMat::FromRows(rows);
      const IntMat kb = saturator.SaturateReduced(tuple);
      CHECK_EQ(kb.Rows(), k);
      const IntMat kg = linalg::ActualGram(kb, amb.scale);
      const Int det = linalg::Det(kg);
      const bool sat = linalg::IsSaturatedSection(tuple, lam_inv);
      const search::ClusterResult cl =
          search::MaximizeCluster(kg, amb.mu, l, copts);
      LOG(INFO) << std::format(
          "  candidate {}: Schur det {}  saturated {}  det K = {}  cluster "
          "(s = {}, beta = {}{})  delta = {:.6g}",
          c, schur_det(level[c]).get_str(), sat, det.get_str(), cl.s,
          cl.beta.get_str(), cl.truncated ? ", truncated" : "",
          std::sqrt(cl.delta2.get_d()));
      if (best_kb.Empty() || cl.delta2 > best_cl.delta2) {
        best_det = det;
        best_kb = kb;
        best_cl = cl;
      }
    }
    const search::ClusterResult &cl = best_cl;
    const std::string name =
        std::format("{}-{}ext-dim{}-det{}", amb.name, absl::GetFlag(FLAGS_base),
                    l, best_det.get_str());
    core::PackingSpec spec = core::MakeBareSectionSpec(
        name, *amb.basis, amb.scale, amb.mu, best_kb, Rat(best_det),
        Factored::FromRat(cl.delta2), amb.check_min_norm);
    if (cl.s > 1) {
      spec.s_points = core::ClusterToSPoints(best_kb, amb.scale, cl.cluster);
      spec.beta = cl.beta;
    }
    const core::Packing res = core::BuildPacking(spec);
    CHECK(res.all_match) << name;
    const auto rec = base::RecordDelta2(l);
    const double rec_delta = rec ? std::sqrt(rec->ToDouble()) : 0.0;
    LOG(INFO) << std::format(
        "*** dim {}: det K = {}, cluster (s = {}, beta = {}{}), delta = {:.6g} "
        "vs record {:.6g}{}",
        l, best_det.get_str(), cl.s, cl.beta.get_str(),
        cl.truncated ? ", truncated" : "", res.delta, rec_delta,
        res.delta > rec_delta ? "  *** BEATS RECORD ***" : "");
    found.push_back({spec, res});
    prev = level;
  }

  std::vector<std::optional<long>> kissing(found.size());
  if (absl::GetFlag(FLAGS_kissing) && !found.empty()) {
    std::vector<search::ContactJob> jobs;
    for (const Found &f : found)
      jobs.push_back(search::MakeContactJob(f.spec.k_basis, f.spec.scale,
                                            f.spec.s_points, f.spec.mu,
                                            f.spec.beta));
    LOG(INFO) << "counting exact kissing numbers of " << found.size()
              << " packing(s)...";
    if (pool.has_value())
      search::ScanMinimalShell(*pool, amb.num_minimal_vectors, jobs);
    else
      search::ScanMinimalVectors(lattices::LeechMinimalVectors(), jobs);
    for (size_t i = 0; i < found.size(); ++i)
      kissing[i] = search::PackingKissingNumber(jobs[i]);
  }
  for (size_t i = 0; i < found.size(); ++i) {
    const EmittedCertificate emitted =
        EmitCertificate(found[i].spec, found[i].packing, amb.name, kissing[i],
                        absl::GetFlag(FLAGS_cert_dir));
    const Certificate &cert = emitted.cert;
    const std::string &path = emitted.path;
    LOG(INFO) << std::format(
        "{}: dim {}, delta {:.6g}, {} delta^2 record{} -- {}", found[i].spec.name,
        found[i].packing.l, found[i].packing.delta, cert.delta2_record_relation(),
        kissing[i]
            ? std::format(", kissing {} {} kissing record {}", *kissing[i],
                          cert.kissing_record_relation(), cert.kissing_record())
            : "",
        path);
  }
  return 0;
}
