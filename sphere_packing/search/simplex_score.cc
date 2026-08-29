#include "sphere_packing/search/simplex_score.h"

#include "sphere_packing/linalg/lattice_ops.h"
#include "sphere_packing/linalg/linalg.h"

#include "absl/log/check.h"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>

namespace antipode::search {
namespace {

// The integer beta numerator of a (d-scaled) dual Gram G: the squared
// diameter of the candidate antipode set {0, b_1, ..., b_k} whose Gram is
// G/d -- max over point norms G_ii and pairwise distances G_ii+G_jj-2G_ij.
Int BNum(const IntMat &G) {
  const long k = G.Rows();
  Int b = G(0, 0);
  for (long i = 0; i < k; ++i) {
    const Int gii = G(i, i);
    if (gii > b)
      b = gii;
    for (long j = i + 1; j < k; ++j) {
      const Int dd = gii + G(j, j) - 2 * G(i, j);
      if (dd > b)
        b = dd;
    }
  }
  return b;
}

// A unimodular elementary row operation on the dual basis: row_i += row_j
// (op = +1), row_i -= row_j (op = -1), or row_i = -row_i (op = 0, j == i).
struct Move {
  int i = 0, j = 0, op = 0;
};

// Fixed deterministic scan order: for each i, all +-row_j (j != i), then the
// sign flip of row i. 2k(k-1) + k moves (66 at k = 6).
std::vector<Move> MoveList(long k) {
  std::vector<Move> out;
  out.reserve(2 * k * (k - 1) + k);
  for (int i = 0; i < k; ++i) {
    for (int j = 0; j < k; ++j)
      if (j != i) {
        out.push_back({i, j, +1});
        out.push_back({i, j, -1});
      }
    out.push_back({i, i, 0});
  }
  return out;
}

// G <- E G E^T for the elementary matrix E of the move: the row op followed
// by the same column op. The column update at (i, i) reads the already
// updated row i, which is exactly what makes the sequential form equal the
// congruence (G'_ii = G_ii + 2 op G_ij + G_jj for op = +-1).
void ApplyGram(const Move &m, IntMat *G) {
  const long k = G->Rows();
  if (m.op == 0) {
    _fmpz_vec_neg(G->RowPtr(m.i), G->RowPtr(m.i), k);
    for (long t = 0; t < k; ++t) // negates (i, i) a second time: net positive
      fmpz_neg(G->Entry(t, m.i), G->Entry(t, m.i));
    return;
  }
  if (m.op > 0) {
    _fmpz_vec_add(G->RowPtr(m.i), G->RowPtr(m.i), G->RowPtr(m.j), k);
    for (long t = 0; t < k; ++t)
      fmpz_add(G->Entry(t, m.i), G->Entry(t, m.i), G->Entry(t, m.j));
  } else {
    _fmpz_vec_sub(G->RowPtr(m.i), G->RowPtr(m.i), G->RowPtr(m.j), k);
    for (long t = 0; t < k; ++t)
      fmpz_sub(G->Entry(t, m.i), G->Entry(t, m.i), G->Entry(t, m.j));
  }
}

// The same move mirrored onto the transform U (plain row op, no congruence),
// keeping the invariant G = U A U^T.
void ApplyTransform(const Move &m, IntMat *U) {
  const long k = U->Cols();
  if (m.op == 0)
    _fmpz_vec_neg(U->RowPtr(m.i), U->RowPtr(m.i), k);
  else if (m.op > 0)
    _fmpz_vec_add(U->RowPtr(m.i), U->RowPtr(m.i), U->RowPtr(m.j), k);
  else
    _fmpz_vec_sub(U->RowPtr(m.i), U->RowPtr(m.i), U->RowPtr(m.j), k);
}

// First-improvement descent on BNum over single moves and, at depth-1
// fixpoints, ordered move pairs. Depth 2 is required: the raw adjugate of
// the dim-43 delta^2 record section is a strict local minimum of the
// single-move neighborhood (b = 1876) whose optimum (b = 1141, beta = 163/560)
// is one composite move away. Every acceptance strictly decreases the positive
// integer b, so the walk terminates; max_moves only bounds junk sections.
void GreedyDescend(IntMat *G, IntMat *U, long max_moves) {
  const std::vector<Move> moves = MoveList(G->Rows());
  Int b = BNum(*G);
  long spent = 0;
  while (spent < max_moves) {
    bool improved = false;
    for (const Move &m : moves) {
      IntMat cand = *G;
      ApplyGram(m, &cand);
      if (BNum(cand) < b) {
        *G = std::move(cand);
        ApplyTransform(m, U);
        b = BNum(*G);
        ++spent;
        improved = true;
        break;
      }
    }
    if (improved)
      continue;
    for (const Move &m1 : moves) {
      IntMat c1 = *G;
      ApplyGram(m1, &c1);
      for (const Move &m2 : moves) {
        IntMat c2 = c1;
        ApplyGram(m2, &c2);
        if (BNum(c2) < b) {
          *G = std::move(c2);
          ApplyTransform(m1, U);
          ApplyTransform(m2, U);
          b = BNum(*G);
          spent += 2;
          improved = true;
          break;
        }
      }
      if (improved)
        break;
    }
    if (!improved)
      return; // depth-2 fixpoint
  }
}

// Gate for the ReduceGramWithTransform seed: replays the library's float
// Cholesky (lattice_ops.cc, kShift = 2^25) but returns false where the
// library would CHECK-abort -- a nav eval must never kill the process on a
// junk section. Margins make the verdict robust to last-ulp differences
// between the two compilations: the pivot must clear a floor proportional to
// the accumulated summand magnitude (which bounds the float cancellation
// error), and proxy entries stay 4x below the library's 4.0e18 limit.
bool ProxyReduceSafe(const IntMat &G) {
  const long r = G.Rows();
  constexpr double kShift = 33554432.0; // 2^25, as in ReduceGramWithTransform
  std::vector<double> c(r * r, 0.0);
  for (long i = 0; i < r; ++i)
    for (long j = 0; j <= i; ++j) {
      double s = G(i, j).get_d();
      double mag = std::abs(s);
      for (long t = 0; t < j; ++t) {
        const double p = c[i * r + t] * c[j * r + t];
        s -= p;
        mag += std::abs(p);
      }
      if (i == j) {
        if (!(s > 1e-9 * std::max(1.0, mag)))
          return false;
        c[i * r + i] = std::sqrt(s);
      } else {
        c[i * r + j] = s / c[j * r + j];
      }
      if (!std::isfinite(c[i * r + j]) ||
          std::abs(c[i * r + j]) * kShift >= 1.0e18)
        return false;
    }
  return true;
}

// Scores the norm-sorted prefixes of the basis {0, b_1, ..., b_k} whose
// d-scaled Gram is G (= U A U^T) and keeps the best in *best. The prefix
// diameter is nondecreasing, so the sweep stops at the first beta >= mu.
void ScorePrefixes(const IntMat &G, const IntMat &U, const Int &d,
                   const Rat &mu, int l, bool from_reduced,
                   SimplexResult *best) {
  const long k = G.Rows();
  std::vector<long> order(k);
  std::iota(order.begin(), order.end(), 0);
  std::sort(order.begin(), order.end(), [&G](long a, long b) {
    const Int na = G(a, a), nb = G(b, b);
    if (na != nb)
      return na < nb;
    return a < b; // deterministic tie-break
  });
  Int b_pref = 0;
  for (long j = 1; j <= k; ++j) {
    const long p = order[j - 1];
    const Int gpp = G(p, p);
    if (gpp > b_pref)
      b_pref = gpp;
    for (long t = 0; t + 1 < j; ++t) {
      const long q = order[t];
      const Int dd = gpp + G(q, q) - 2 * G(p, q);
      if (dd > b_pref)
        b_pref = dd;
    }
    const Rat beta(b_pref, d);
    if (beta >= mu)
      return; // nondecreasing in j: nothing later qualifies either
    const Rat delta2 =
        Rat(j + 1) * Rat(j + 1) * RPow((mu - beta) / 4, l) / Rat(d);
    if (delta2 > best->delta2) {
      best->s = j + 1;
      best->beta = beta;
      best->delta2 = delta2;
      best->used_reduced_seed = from_reduced;
      IntMat cl(j, k);
      for (long t = 0; t < j; ++t)
        _fmpz_vec_set(cl.RowPtr(t), U.RowPtr(order[t]), k);
      best->cluster = std::move(cl);
    }
  }
}

} // namespace

SimplexResult SimplexScore(const IntMat &k_gram, const Rat &mu, int l,
                           const SimplexOptions &opts) {
  const long k = k_gram.Rows();
  CHECK_GT(k, 0);
  CHECK_EQ(k_gram.Cols(), k);
  const Int d = linalg::Det(k_gram);
  CHECK(d > 0) << "SimplexScore: section Gram is singular/indefinite";
  const IntMat A = linalg::Adjugate(k_gram); // d * K^-1: the d-scaled dual Gram

  // s = 1 baseline (the plain base packing L), always valid.
  SimplexResult best;
  best.s = 1;
  best.beta = Rat(0);
  best.delta2 = RPow(mu / 4, l) / Rat(d);
  best.cluster = IntMat(0, k);

  // Identity seed, always: kg arrives LLL-reduced (Saturate), and its dual
  // basis is (close to) the simplex shape on every known optimum -- the
  // reduced seed alone would miss the dim-43 delta^2 record.
  IntMat g1 = A;
  IntMat u1 = IntMat::Identity(k);
  GreedyDescend(&g1, &u1, opts.max_moves);
  ScorePrefixes(g1, u1, d, mu, l, /*from_reduced=*/false, &best);

  // Supplementary seed: Gram-only LLL/BKZ of A (k = 1 is trivial).
  if (opts.try_reduced_seed && k >= 2 && ProxyReduceSafe(A)) {
    IntMat u2;
    IntMat g2 = linalg::ReduceGramWithTransform(A, &u2);
    GreedyDescend(&g2, &u2, opts.max_moves);
    ScorePrefixes(g2, u2, d, mu, l, /*from_reduced=*/true, &best);
  }
  return best;
}

} // namespace antipode::search
