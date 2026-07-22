#include "antipode/core/antipode.h"

#include "antipode/linalg/lattice_ops.h"
#include "antipode/linalg/linalg.h"

#include "absl/log/check.h"

#include <cmath>
#include <utility>

namespace antipode {
namespace {

// Orthogonal projection of an ambient vector w onto U = span(rows of K):
//   pi_U(w) = w P with the (symmetric) projector P = K^T (K K^T)^{-1} K,
// precomputed exactly over Q once per construction.
class UProjector {
public:
  explicit UProjector(const IntMat &k_basis) {
    const long k = k_basis.Rows();
    const long n = k_basis.Cols();
    RatMat gk_inv = InverseRat(Gram(k_basis));
    RatMat kq(k_basis); // k x n
    RatMat kqt(n, k);
    fmpq_mat_transpose(kqt.raw(), kq.raw()); // kqt = K^T
    RatMat tmp(n, k);
    fmpq_mat_mul(tmp.raw(), kqt.raw(), gk_inv.raw()); // tmp = K^T (K K^T)^{-1}
    p_ = RatMat(n, n);
    fmpq_mat_mul(p_.raw(), tmp.raw(), kq.raw()); // P = K^T (K K^T)^{-1} K
  }

  RatVec Project(const RatVec &w) const {
    const long n = p_.Rows();
    RatVec out(n);
    Rat t; // reused scratch; the accumulation stays in-place in out's storage
    for (long d = 0; d < n; ++d) {
      fmpq *o = out.at(d); // out_d
      for (long a = 0; a < n; ++a) {
        if (fmpq_is_zero(w.at(a))) // skip w_a == 0
          continue;
        fmpq_mul(t.raw(), w.at(a), p_.Entry(a, d)); // t = w_a * P(a,d)
        fmpq_add(o, o, t.raw());                    // out_d += t  (out = w P)
      }
    }
    return out;
  }
  RatVec Project(const IntVec &w) const { return Project(ToRatVec(w)); }

private:
  RatMat p_;
};

} // namespace

Result RunConstruction(const Construction &c) {
  const long n = c.lambda_basis.Rows();
  const long k = c.k_basis.Rows();
  const Int &scale = c.scale;

  Result res;
  res.name = c.name;
  res.s = c.s_points.size();

  // --- L = Lambda ∩ V and its determinant ---
  IntMat l_basis = IntersectOrthogonal(c.lambda_basis, c.k_basis);
  res.l = l_basis.Rows();
  CHECK_EQ(res.l, n - k) << "unexpected rank of L";
  Int det_int = Det(Gram(l_basis));
  res.det_l = Rat(det_int) / RPow(Rat(scale), res.l);
  res.det_l_matches = (res.det_l == c.expected_det_l);

  // --- K is a genuine cross-section K = Lambda ∩ U ---
  // Express each k_basis row in the Lambda basis (T is k x n; the solve
  // CHECK-fails if a row is not in Lambda), then require the row lattice of T
  // to be saturated in Z^n. Via Lambda ~ Z^n that is exactly K = Lambda ∩ U,
  // not a finite-index sublattice. Saturation <=> the content (gcd of the k x k
  // minors) of T is 1, computed as the covolume of T's columns in Z^k.
  IntMat coords(k, n);
  for (long i = 0; i < k; ++i) {
    IntVec x;
    CHECK(SolveIntegerLinear(c.lambda_basis, c.k_basis.RowVec(i), &x))
        << "k_basis row not in Lambda";
    coords.SetRow(i, x);
  }
  IntMat coords_t(n, k);
  fmpz_mat_transpose(coords_t.raw(),
                     coords.raw()); // columns = coords of each k row
  CHECK_EQ(Det(HermiteBasis(coords_t)), Int(1))
      << "k_basis is not a saturated cross-section of Lambda";

  // --- minimal norm of Lambda: no vector shorter than mu ---
  Int mu_int = Int(c.mu.get_num() * scale / c.mu.get_den());
  CHECK(c.mu * scale == Rat(mu_int)) << "mu*scale must be integral";
  if (c.check_min_norm)
    CHECK(EnumerateShortVectors(c.lambda_basis, mu_int - 1).empty())
        << "Lambda has a vector shorter than mu";

  UProjector proj(c.k_basis);
  // Rational copies of the K rows, for inner products with S points.
  std::vector<RatVec> k_rows_rat;
  k_rows_rat.reserve(k);
  for (long j = 0; j < k; ++j)
    k_rows_rat.push_back(ToRatVec(c.k_basis.RowVec(j)));

  // --- S ⊂ M, u_0 = 0, u_i in U, pairwise dist^2 <= beta, distinct ---
  CHECK(c.s_points[0] == RatVec(n)) << "s_points[0] must be 0";
  Int min_k = MinNorm2(c.k_basis); // K min norm (scaled)
  CHECK(Rat(min_k) / scale > c.beta) << "beta must be < min norm of K";
  for (size_t i = 0; i < c.s_points.size(); ++i) {
    const RatVec &u = c.s_points[i];
    CHECK(proj.Project(u) == u) << "u_" << i << " not in U";
    for (long j = 0; j < k; ++j) {
      Rat ip = Dot(u, k_rows_rat[j]) / scale;
      CHECK(ip.get_den() == 1) << "u_" << i << " not in M = K*";
    }
    for (size_t jx = 0; jx < i; ++jx) {
      RatVec diff(n);
      for (long d = 0; d < n; ++d)
        fmpq_sub(diff.at(d), u.at(d),
                 c.s_points[jx].at(d)); // diff = u_i - u_jx
      CHECK(!diff.IsZero()) << "duplicate S points";
      Rat d2 = Dot(diff, diff) / scale;
      CHECK(d2 <= c.beta) << "pairwise dist^2 exceeds beta";
    }
  }

  // --- center density delta^2 = s^2 * ((mu-beta)/4)^l / det L ---
  Rat rho2 = (c.mu - c.beta) / 4;
  Rat delta2 = Rat(res.s) * Rat(res.s) * RPow(rho2, res.l) / res.det_l;
  res.delta2 = Factored::FromRat(delta2);
  res.delta = std::sqrt(delta2.get_d());
  res.delta2_matches = (res.delta2 == c.expected_delta2);
  res.min_dist2 = c.mu - c.beta;

  // --- witness translate representatives t_i for every u_i ---
  // For each u_i (i >= 1) exhibit a w in Lambda with pi_U(w) = u_i by solving
  // <w, k_j> = <u_i, k_j> for all j (solvable exactly because u_i lies in
  // M = pi_U(Lambda)); then t_i = pi_V(w) = w - u_i represents the i-th
  // translate of L. This both fills the description output and constructively
  // certifies S subset pi_U(Lambda).
  res.translates.assign(c.s_points.size(), RatVec(n));
  IntMat a_map(n, k); // a_map[a][j] = <B_a, k_j>
  for (long a = 0; a < n; ++a)
    for (long j = 0; j < k; ++j)
      a_map.Set(a, j, Dot(c.lambda_basis.RowPtr(a), c.k_basis.RowPtr(j), n));
  for (size_t i = 1; i < c.s_points.size(); ++i) {
    IntVec t(k);
    for (long j = 0; j < k; ++j) {
      Rat ip = Dot(c.s_points[i], k_rows_rat[j]);
      CHECK(ip.get_den() == 1) << "u_" << i << " inner product not integral";
      t.Set(j, Int(ip.get_num()));
    }
    IntVec x;
    CHECK(SolveIntegerLinear(a_map, t, &x))
        << "u_" << i << " not in pi_U(Lambda)";
    // w = x . lambda_basis is a lattice vector (integer scaled coordinates).
    IntVec w(n);
    for (long a = 0; a < n; ++a)
      if (!fmpz_is_zero(x.at(a)))
        // w += x_a * lambda_basis_row_a  (w = x . lambda_basis)
        _fmpz_vec_scalar_addmul_fmpz(w.data(), c.lambda_basis.RowPtr(a), n,
                                     x.at(a));
    CHECK(proj.Project(w) == c.s_points[i])
        << "translate projection mismatch for u_" << i;
    RatVec tr(n);
    for (long d = 0; d < n; ++d) {
      fmpq_set_fmpz(tr.at(d), w.at(d));                  // tr_d = w_d
      fmpq_sub(tr.at(d), tr.at(d), c.s_points[i].at(d)); // tr = w - u_i
    }
    res.translates[i] = std::move(tr);
  }

  // --- kissing number (optional): minimal vectors of Lambda whose U-projection
  // is a nonzero point of S. Computed whenever the minimal vectors are
  // supplied; compared to the paper only when expected_kissing >= 0. ---
  if (c.lambda_min_vectors != nullptr) {
    long count = 0;
    for (const IntVec &w : *c.lambda_min_vectors) {
      RatVec pu = proj.Project(w);
      for (size_t i = 1; i < c.s_points.size(); ++i)
        if (pu == c.s_points[i]) {
          ++count;
          break;
        }
    }
    res.kissing = count;
    res.kissing_matches =
        (c.expected_kissing < 0) || (count == c.expected_kissing);
  } else {
    res.kissing_matches = true; // not checked
  }

  res.l_basis = LLLReduce(l_basis);
  res.ok = res.det_l_matches && res.delta2_matches && res.kissing_matches;
  return res;
}

} // namespace antipode
