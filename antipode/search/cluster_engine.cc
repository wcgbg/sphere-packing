#include "antipode/search/cluster_engine.h"

#include "antipode/linalg/lattice_ops.h"
#include "antipode/linalg/linalg.h"

#include "absl/log/check.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <deque>
#include <limits>
#include <set>
#include <utility>
#include <vector>

namespace antipode::search {
namespace {

// Maximum clique via Tomita-style branch-and-bound with greedy-coloring bounds
// (MCS). Adjacency is one flat bitset row per vertex (words words each).
// Vertex counts here are usually small (dual points within beta of the
// origin); a shared node budget (see ClusterOptions::max_clique_nodes) turns
// the search into a best-effort lower bound on the dense graphs where
// branch-and-bound explodes.
//
// M6: Expand dominated the whole SA-search profile, so a search-tree node now
// costs no allocation -- candidate sets and coloring orders live in lazily
// grown per-depth workspaces -- and the greedy coloring walks set bits
// word-by-word instead of testing every vertex bit. The traversal order (and
// hence every result and the budget consumption) is identical to the original
// bit-by-bit version.
class MaxClique {
public:
  // `budget` (may be null = unlimited) is decremented per search-tree node and
  // shared across calls; when it hits zero the search stops and returns the
  // best clique found so far -- a genuine clique, so callers degrade to a
  // lower bound, never an overcount.
  MaxClique(int n, std::vector<uint64_t> adj, long *budget = nullptr)
      : n_(n), words_((n + 63) / 64), adj_(std::move(adj)), budget_(budget) {}

  // Returns a (budget permitting: maximum) clique as vertex indices.
  std::vector<int> Solve(bool *exhausted = nullptr) {
    cur_.clear();
    best_.clear();
    if (n_ > 0) {
      scratch_.assign(2 * words_, 0);
      Workspace &w = WorkspaceAt(0);
      std::fill(w.p.begin(), w.p.end(), ~uint64_t{0});
      if (n_ & 63)
        w.p[words_ - 1] >>= 64 - (n_ & 63);
      Expand(0);
    }
    if (exhausted != nullptr)
      *exhausted = exhausted_;
    return best_;
  }

private:
  struct Workspace {
    std::vector<uint64_t> p;   // candidate set at this depth
    std::vector<int> order;    // color-sorted vertices of p
    std::vector<int> color_of; // color_of[i] = color of order[i] (clique bound)
  };

  // Deque on purpose: growing it must not invalidate the references still
  // held by the outer recursion frames.
  Workspace &WorkspaceAt(size_t depth) {
    while (ws_.size() <= depth) {
      ws_.emplace_back();
      ws_.back().p.resize(words_);
    }
    return ws_[depth];
  }

  const uint64_t *Adj(int v) const { return adj_.data() + size_t(v) * words_; }

  // Greedy coloring of the candidate set w.p: emit vertices grouped by
  // ascending color and ascending index within a color, with color_of[i] a
  // valid clique-size upper bound for the suffix order[i..].
  void ColorSort(Workspace &w) {
    w.order.clear();
    w.color_of.clear();
    uint64_t *uncolored = scratch_.data();
    uint64_t *avail = scratch_.data() + words_;
    std::copy(w.p.begin(), w.p.end(), uncolored);
    for (int color = 1;; ++color) {
      int t0 = 0;
      while (t0 < words_ && uncolored[t0] == 0)
        ++t0;
      if (t0 == words_)
        return;
      std::copy(uncolored + t0, uncolored + words_, avail + t0);
      for (int t = t0; t < words_; ++t) {
        while (avail[t] != 0) {
          const int b = __builtin_ctzll(avail[t]);
          const int v = t * 64 + b;
          uncolored[t] &= ~(uint64_t{1} << b);
          avail[t] &= ~(uint64_t{1} << b);
          // Remove v's neighbours from this color class (independent set).
          // Words before t are already exhausted, so start at t.
          const uint64_t *nb = Adj(v);
          for (int u = t; u < words_; ++u)
            avail[u] &= ~nb[u];
          w.order.push_back(v);
          w.color_of.push_back(color);
        }
      }
    }
  }

  void Expand(size_t depth) {
    if (budget_ != nullptr) {
      if (*budget_ <= 0) {
        exhausted_ = true;
        return;
      }
      --*budget_;
    }
    Workspace &w = WorkspaceAt(depth);
    Workspace &next = WorkspaceAt(depth + 1);
    ColorSort(w);
    for (int idx = static_cast<int>(w.order.size()) - 1; idx >= 0; --idx) {
      // Colors are non-decreasing in idx, so once the bound fails here it
      // fails for all earlier idx too.
      if (static_cast<int>(cur_.size()) + w.color_of[idx] <=
          static_cast<int>(best_.size()))
        return;
      const int v = w.order[idx];
      // Candidates for extending with v: w.p (still holding order[0..idx])
      // intersected with N(v); v itself is excluded (no self-loop).
      const uint64_t *nb = Adj(v);
      uint64_t any = 0;
      for (int u = 0; u < words_; ++u) {
        next.p[u] = w.p[u] & nb[u];
        any |= next.p[u];
      }
      cur_.push_back(v);
      if (any == 0) {
        if (cur_.size() > best_.size())
          best_ = cur_;
      } else {
        Expand(depth + 1);
      }
      cur_.pop_back();
      // Drop v for the remaining iterations.
      w.p[v >> 6] &= ~(uint64_t{1} << (v & 63));
    }
  }

  int n_ = 0;
  int words_ = 0;
  std::vector<uint64_t> adj_;
  long *budget_ = nullptr;
  bool exhausted_ = false;
  std::vector<int> cur_;
  std::vector<int> best_;
  std::deque<Workspace> ws_;
  std::vector<uint64_t> scratch_; // ColorSort scratch: uncolored + avail
};

// Scalar bridge shared by the two sweep instantiations (int64 / exact Int).
inline Rat RatOf(long v) { return Rat(v); }
inline Rat RatOf(const Int &v) { return Rat(v); }

// Indices of the max_points smallest-norm points, in nth_element order;
// empty when no truncation is needed. Comparator decisions are identical for
// the int64 and Int instantiations, so both paths keep the same subset.
template <typename T>
std::vector<int> TruncationOrder(const std::vector<T> &norm, long max_points) {
  const long m = static_cast<long>(norm.size());
  if (max_points <= 0 || m <= max_points)
    return {};
  std::vector<int> ord(m);
  for (long a = 0; a < m; ++a)
    ord[a] = static_cast<int>(a);
  std::nth_element(ord.begin(), ord.begin() + max_points, ord.end(),
                   [&norm](int x, int y) { return norm[x] < norm[y]; });
  ord.resize(max_points);
  return ord;
}

// Candidate beta numerators: the distinct realized values of {y^T A y,
// (y-z)^T A (y-z)} that are <= b_max, ascending. 0 (the s=1 base packing) is
// the caller's baseline and is never realized here (A is positive definite).
template <typename T>
std::vector<T> CollectBetas(const std::vector<T> &norm,
                            const std::vector<T> &dist, const T &b_max) {
  const size_t m = norm.size();
  std::set<T> s;
  for (size_t a = 0; a < m; ++a) {
    if (norm[a] <= b_max)
      s.insert(norm[a]);
    for (size_t b = a + 1; b < m; ++b)
      if (dist[a * m + b] <= b_max)
        s.insert(dist[a * m + b]);
  }
  return std::vector<T>(s.begin(), s.end());
}

// Sweep beta ascending, take the max clique on the induced graph, score
// delta^2, keep the best (spec 3.4 steps 4-5). norm/dist hold the exact
// integer numerators (dist flat m x m); T is int64_t on the fast path and Int
// on the fallback -- every comparison is exact in both, so the paths cannot
// disagree where both apply. Updates *best / *truncated in place.
template <typename T>
void SweepBetas(const std::vector<T> &norm, const std::vector<T> &dist,
                const std::vector<T> &betas, const std::vector<IntVec> &P,
                long k, const Int &d, const Rat &mu, int l,
                const ClusterOptions &opts, ClusterResult *best,
                bool *truncated) {
  const size_t m = norm.size();

  // s is at most |P| + 1 (all dual points plus the origin). Iterating beta
  // ascending, once the most optimistic score at this beta -- (|P|+1)^2 times
  // ((mu-beta)/4)^l / d, monotonically decreasing in beta -- cannot beat the
  // current best, no larger beta can either.
  const Rat s_max_sq = Rat(long(m) + 1) * Rat(long(m) + 1);
  long clique_budget = opts.max_clique_nodes;
  long *clique_budget_left =
      opts.max_clique_nodes > 0 ? &clique_budget : nullptr;
  for (const T &b_num : betas) {
    const Rat beta = RatOf(b_num) / Rat(d);
    const Rat rho2_pow = RPow((mu - beta) / 4, l); // ((mu-beta)/4)^l
    const Rat optimistic = s_max_sq * rho2_pow / Rat(d);
    if (optimistic <= best->delta2)
      break; // this and every larger beta are hopeless
    // Same argument against the caller's floor: optimistic strictly decreases
    // in beta, so nothing past here can reach it. Strict, to keep exact ties.
    if (opts.score_floor.has_value() && optimistic < *opts.score_floor)
      break;

    // Vertices within beta of the origin.
    std::vector<int> verts;
    verts.reserve(m);
    for (size_t a = 0; a < m; ++a)
      if (norm[a] <= b_num)
        verts.push_back(static_cast<int>(a));
    const int nv = static_cast<int>(verts.size());
    if (nv == 0)
      continue;

    // s <= nv + 1 here, which is far tighter than |P| + 1 at small beta. Max
    // clique is by far the most expensive step, so refusing to run it on a
    // beta that provably cannot improve the best (or reach the caller's
    // floor) is what keeps long thin sections tractable. nv grows with beta,
    // so this is a skip, not a break.
    const Rat optimistic_nv = Rat(nv + 1) * Rat(nv + 1) * rho2_pow / Rat(d);
    if (optimistic_nv <= best->delta2)
      continue;
    if (opts.score_floor.has_value() && optimistic_nv < *opts.score_floor)
      continue;

    // Induced adjacency: a~b iff their distance <= beta.
    const int words = (nv + 63) / 64;
    std::vector<uint64_t> adj(size_t(nv) * words, 0);
    for (int i = 0; i < nv; ++i) {
      const T *row_vi = dist.data() + size_t(verts[i]) * m;
      for (int j = i + 1; j < nv; ++j)
        if (row_vi[verts[j]] <= b_num) {
          adj[size_t(i) * words + (j >> 6)] |= uint64_t{1} << (j & 63);
          adj[size_t(j) * words + (i >> 6)] |= uint64_t{1} << (i & 63);
        }
    }

    bool clique_exhausted = false;
    std::vector<int> clique = MaxClique(nv, std::move(adj), clique_budget_left)
                                  .Solve(&clique_exhausted);
    const long s = static_cast<long>(clique.size()) + 1; // + implicit origin
    const Rat delta2 = Rat(s) * Rat(s) * rho2_pow / Rat(d);

    if (delta2 > best->delta2) {
      best->s = s;
      best->beta = beta;
      best->delta2 = delta2;
      IntMat cl(s - 1, k);
      for (int i = 0; i < static_cast<int>(clique.size()); ++i)
        cl.SetRow(i, P[verts[clique[i]]]);
      best->cluster = std::move(cl);
    }
    if (clique_exhausted) {
      // Out of clique budget: larger betas only get denser. Keep what we
      // have as a lower bound and stop the sweep.
      *truncated = true;
      break;
    }
  }
}

// The M6 int64 fast path's admission check: true iff every |A_ij| and every
// dual coordinate |y_i| fits a machine word and 4 k^2 maxA maxy^2 < 2^62 --
// which bounds every y^T A y, every pairwise distance (Cauchy-Schwarz keeps
// the cross terms below the norms' bound) and, crucially, every intermediate
// partial sum of their evaluation, so no int64 operation can overflow. On
// success fills a64 (k x k) and p64 (m x k, row-major). On failure the caller
// runs the exact fmpz pipeline instead -- a bound violation is never a skip
// and can never produce a wrong value (spec pitfall 5).
bool TryInt64Dual(const IntMat &A, const std::vector<IntVec> &P,
                  std::vector<int64_t> *a64, std::vector<int64_t> *p64) {
  const long k = A.Rows();
  if (k > 64)
    return false; // keeps 4 k^2 maxA maxy^2 well inside unsigned __int128
  unsigned long max_a = 0, max_y = 0;
  a64->assign(size_t(k) * k, 0);
  for (long i = 0; i < k; ++i)
    for (long j = 0; j < k; ++j) {
      const fmpz *e = A.Entry(i, j);
      if (!fmpz_fits_si(e))
        return false;
      const long v = fmpz_get_si(e); // v = A_ij
      const unsigned long av = v < 0 ? 0ul - (unsigned long)v : v;
      max_a = std::max(max_a, av);
      (*a64)[size_t(i) * k + j] = v;
    }
  p64->assign(P.size() * k, 0);
  for (size_t a = 0; a < P.size(); ++a)
    for (long i = 0; i < k; ++i) {
      const fmpz *e = P[a].at(i);
      if (!fmpz_fits_si(e))
        return false;
      const long v = fmpz_get_si(e); // v = y_i
      const unsigned long av = v < 0 ? 0ul - (unsigned long)v : v;
      max_y = std::max(max_y, av);
      (*p64)[a * k + i] = v;
    }
  if (max_y > (1ul << 20))
    return false; // also keeps the 128-bit product itself from overflowing
  const unsigned __int128 qf4 =
      (unsigned __int128)(4 * k * k) * max_a * max_y * max_y;
  return qf4 < ((unsigned __int128)1 << 62);
}

} // namespace

IntMat ActualSectionGram(const IntMat &k_basis, const Int &scale) {
  IntMat g = Gram(k_basis);
  const long k = g.Rows();
  IntMat out(k, k);
  for (long i = 0; i < k; ++i)
    for (long j = 0; j < k; ++j) {
      Int e = g(i, j);
      CHECK(e % scale == 0)
          << "ActualSectionGram: section Gram not divisible by scale";
      out.Set(i, j, e / scale);
    }
  return out;
}

ClusterResult MaximizeCluster(const IntMat &k_gram, const Rat &mu, int l,
                              const ClusterOptions &opts) {
  const long k = k_gram.Rows();
  CHECK_GT(k, 0);
  CHECK_EQ(k_gram.Cols(), k);

  const Int d = Det(k_gram);
  CHECK(d > 0) << "MaximizeCluster: section Gram is singular/indefinite";
  const IntMat A = Adjugate(k_gram);

  const Rat beta_cap = opts.beta_cap.has_value() ? *opts.beta_cap : mu / 2;
  CHECK(beta_cap > 0);

  // Enumerate the dual points P = { y != 0 : y^T A y <= d*beta_cap }.
  // The norm bound is an integer: floor(d * beta_cap) (both positive).
  const Rat dbc = Rat(d) * beta_cap;
  const Int bound = dbc.get_num() / dbc.get_den();
  std::vector<IntVec> P =
      EnumerateGramVectors(A, bound, /*one_per_pair=*/false);

  // Largest admissible beta numerator: <= bound (beta <= beta_cap) and
  // < d*mu (beta < mu strictly) -- never an off-grid beta (spec pitfall 6).
  const Rat dmu = Rat(d) * mu;
  const Int dmu_num = dmu.get_num(), dmu_den = dmu.get_den();
  Int b_max;
  // b_max = floor(d*mu), minus one when d*mu is integral (strict beta < mu).
  fmpz_fdiv_q(b_max.raw(), dmu_num.raw(), dmu_den.raw());
  if (dmu_den == Int(1))
    b_max -= 1;
  if (bound < b_max)
    b_max = bound;

  // delta^2 baseline for s=1 (the plain base packing L): 1 * (mu/4)^l / d.
  ClusterResult best;
  best.s = 1;
  best.beta = 0;
  best.delta2 = RPow(mu / 4, l) / Rat(d);
  best.cluster = IntMat(0, k);
  bool truncated = false;

  // M6 fast path: for every real section the checked bounds admit int64, and
  // norms, pairwise distances (via the cached cross terms W = P A), the beta
  // grid and the adjacency tests all run in machine words. Junk sections
  // whose magnitudes exceed the proof run the identical pipeline on fmpz.
  std::vector<int64_t> a64, p64;
  if (TryInt64Dual(A, P, &a64, &p64)) {
    size_t m = P.size();
    // W row a = A y_a (A is symmetric); norm[a] = y_a . W_a.
    std::vector<int64_t> w(m * k), norm(m);
    for (size_t a = 0; a < m; ++a) {
      const int64_t *y = &p64[a * k];
      int64_t na = 0;
      for (long j = 0; j < k; ++j) {
        int64_t s = 0;
        for (long i = 0; i < k; ++i)
          s += a64[size_t(i) * k + j] * y[i];
        w[a * k + j] = s;
        na += s * y[j];
      }
      norm[a] = na;
    }

    // Truncation to the max_points shortest dual points: a clique in the
    // subset is still a valid cluster, so the result degrades to a lower
    // bound (flagged) instead of blowing up on the O(|P|^2) distance matrix.
    const std::vector<int> ord = TruncationOrder(norm, opts.max_points);
    if (!ord.empty()) {
      std::vector<IntVec> kept_p;
      kept_p.reserve(ord.size());
      std::vector<int64_t> kept_p64(ord.size() * k), kept_w(ord.size() * k),
          kept_norm(ord.size());
      for (size_t i = 0; i < ord.size(); ++i) {
        kept_p.push_back(std::move(P[ord[i]]));
        std::copy_n(&p64[size_t(ord[i]) * k], k, &kept_p64[i * k]);
        std::copy_n(&w[size_t(ord[i]) * k], k, &kept_w[i * k]);
        kept_norm[i] = norm[ord[i]];
      }
      P = std::move(kept_p);
      p64 = std::move(kept_p64);
      w = std::move(kept_w);
      norm = std::move(kept_norm);
      m = P.size();
      truncated = true;
    }

    // dist(a,b) = |y_a|^2_A + |y_b|^2_A - 2 y_a . W_b, flat m x m.
    std::vector<int64_t> dist(m * m);
    for (size_t a = 0; a < m; ++a) {
      const int64_t *ya = &p64[a * k];
      for (size_t b = a + 1; b < m; ++b) {
        const int64_t *wb = &w[b * k];
        int64_t cross = 0;
        for (long j = 0; j < k; ++j)
          cross += ya[j] * wb[j];
        const int64_t dd = norm[a] + norm[b] - 2 * cross;
        dist[a * m + b] = dd;
        dist[b * m + a] = dd;
      }
    }

    const int64_t b_max64 = b_max.fits_slong_p()
                                ? b_max.get_si()
                                : std::numeric_limits<int64_t>::max();
    const std::vector<int64_t> betas = CollectBetas(norm, dist, b_max64);
    SweepBetas(norm, dist, betas, P, k, d, mu, l, opts, &best, &truncated);
  } else {
    // Exact fallback: the same pipeline on fmpz.
    size_t m = P.size();
    IntMat w(m, k); // W row a = A y_a
    std::vector<Int> norm(m);
    for (size_t a = 0; a < m; ++a) {
      for (long j = 0; j < k; ++j)
        // w(a,j) = <A_row_j, y_a> (row j = column j: A is symmetric)
        _fmpz_vec_dot(w.Entry(a, j), A.RowPtr(j), P[a].data(), k);
      // norm[a] = y_a . W_a = y_a^T A y_a
      _fmpz_vec_dot(norm[a].raw(), w.RowPtr(a), P[a].data(), k);
    }

    const std::vector<int> ord = TruncationOrder(norm, opts.max_points);
    if (!ord.empty()) {
      std::vector<IntVec> kept_p;
      kept_p.reserve(ord.size());
      IntMat kept_w(ord.size(), k);
      std::vector<Int> kept_norm(ord.size());
      for (size_t i = 0; i < ord.size(); ++i) {
        kept_p.push_back(std::move(P[ord[i]]));
        // kept_w row i = w row ord[i]
        _fmpz_vec_set(kept_w.RowPtr(i), w.RowPtr(ord[i]), k);
        kept_norm[i] = std::move(norm[ord[i]]);
      }
      P = std::move(kept_p);
      w = std::move(kept_w);
      norm = std::move(kept_norm);
      m = P.size();
      truncated = true;
    }

    std::vector<Int> dist(m * m);
    Int cross;
    for (size_t a = 0; a < m; ++a)
      for (size_t b = a + 1; b < m; ++b) {
        // cross = y_a . W_b = y_a^T A y_b
        _fmpz_vec_dot(cross.raw(), P[a].data(), w.RowPtr(b), k);
        fmpz *dd = dist[a * m + b].raw();
        fmpz_add(dd, norm[a].raw(), norm[b].raw()); // dd = |y_a|^2 + |y_b|^2
        fmpz_mul_2exp(cross.raw(), cross.raw(), 1); // cross *= 2
        fmpz_sub(dd, dd, cross.raw());              // dd -= 2 y_a . W_b
        dist[b * m + a] = dist[a * m + b];
      }

    const std::vector<Int> betas = CollectBetas(norm, dist, b_max);
    SweepBetas(norm, dist, betas, P, k, d, mu, l, opts, &best, &truncated);
  }

  best.truncated = truncated;
  best.delta = std::sqrt(best.delta2.get_d());
  if (opts.record_delta2.has_value()) {
    best.has_record = true;
    const Rat rec = opts.record_delta2->ToRat();
    best.beats_record = best.delta2 > rec;
    best.ties_record = best.delta2 == rec;
  }
  return best;
}

} // namespace antipode::search
