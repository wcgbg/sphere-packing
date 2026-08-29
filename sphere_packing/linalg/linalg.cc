#include "sphere_packing/linalg/linalg.h"

#include "absl/log/check.h"

namespace antipode::linalg {

IntMat Gram(const IntMat &B) {
  IntMat g(B.Rows(), B.Rows());
  if (B.Rows() == 0)
    return g;
  IntMat bt(B.Cols(), B.Rows());
  fmpz_mat_transpose(bt.raw(), B.raw());    // bt = B^T
  fmpz_mat_mul(g.raw(), B.raw(), bt.raw()); // g = B B^T
  return g;
}

IntMat ScaleGram(const IntMat &actual, const Int &scale) {
  IntMat g(actual.Rows(), actual.Cols());
  fmpz_mat_scalar_mul_fmpz(g.raw(), actual.raw(),
                           scale.raw()); // g = scale * actual
  return g;
}

IntMat UnscaleGram(const IntMat &scaled, const Int &scale) {
  const long r = scaled.Rows();
  IntMat out(r, scaled.Cols());
  for (long i = 0; i < r; ++i)
    for (long j = 0; j < scaled.Cols(); ++j) {
      const Int e = scaled(i, j);
      CHECK(e % scale == 0)
          << "UnscaleGram: Gram entry " << e.get_str() << " at (" << i << ","
          << j << ") is not divisible by the scale " << scale.get_str();
      out.Set(i, j, e / scale);
    }
  return out;
}

IntMat ActualGram(const IntMat &B, const Int &scale) {
  return UnscaleGram(Gram(B), scale);
}

Int QuadForm(const IntMat &G, const IntVec &y) {
  const long k = G.Rows();
  CHECK_EQ(y.size(), k);
  Int acc, row_dot, prod;
  for (long i = 0; i < k; ++i) {
    _fmpz_vec_dot(row_dot.raw(), G.RowPtr(i), y.data(), k); // row_dot = (G y)_i
    fmpz_mul(prod.raw(), row_dot.raw(), y.at(i)); // prod = (G y)_i * y_i
    fmpz_add(acc.raw(), acc.raw(), prod.raw());   // acc += prod
  }
  return acc;
}

Int Det(const IntMat &a) {
  CHECK_EQ(a.Rows(), a.Cols());
  if (a.Rows() == 0)
    return Int(1);
  Int d;
  fmpz_mat_det(d.raw(), a.raw()); // d = det(a)
  return d;
}

IntMat Adjugate(const IntMat &a) {
  const long n = a.Rows();
  CHECK_EQ(n, a.Cols());
  IntMat adj(n, n);
  if (n == 0)
    return adj;
  // fmpz_mat_inv gives A * B = den * I; the adjugate is B * (det / den),
  // integral because den | det.
  Int den;
  int ok = fmpz_mat_inv(adj.raw(), den.raw(), a.raw()); // adj = den * a^{-1}
  CHECK(ok) << "Adjugate: singular matrix";
  const Int d = Det(a);
  // Cheap divisibility check + exact division (not two full divisions).
  CHECK(fmpz_divisible(d.raw(), den.raw())) // den | det ?
      << "Adjugate: den does not divide det";
  Int scale;
  fmpz_divexact(scale.raw(), d.raw(), den.raw()); // scale = det / den
  fmpz_mat_scalar_mul_fmpz(adj.raw(), adj.raw(),
                           scale.raw()); // adj = scale * adj = det * a^{-1}
  return adj;
}

IntMat HermiteBasis(const IntMat &gens) {
  if (gens.Rows() == 0)
    return IntMat(0, gens.Cols()); // empty lattice, but keep the ambient dim
  IntMat h(gens.Rows(), gens.Cols());
  fmpz_mat_hnf(h.raw(), gens.raw()); // h = HNF(gens)
  long r = gens.Rows();
  while (r > 0 && h.IsZeroRow(r - 1))
    --r;
  IntMat out(r, gens.Cols());
  for (long i = 0; i < r; ++i)
    out.SetRow(i, h.RowVec(i));
  return out;
}

IntMat SaturateRowSpan(const IntMat &M) {
  const long m = M.Rows();
  const long n = M.Cols();
  if (m == 0)
    return IntMat(0, n);
  IntMat mt(n, m);
  fmpz_mat_transpose(mt.raw(), M.raw()); // mt = M^T
  IntMat h(n, m), u(n, n);
  // h = U*mt in HNF, u = U unimodular; the r nonzero rows of h come first.
  fmpz_mat_hnf_transform(h.raw(), u.raw(), mt.raw());
  long r = 0;
  while (r < n && !h.IsZeroRow(r))
    ++r;
  IntMat uinv(n, n);
  Int den;
  int ok = fmpz_mat_inv(uinv.raw(), den.raw(), u.raw()); // uinv = den * U^{-1}
  CHECK(ok) << "SaturateRowSpan: HNF transform not invertible";
  CHECK(abs(den) == Int(1)) << "SaturateRowSpan: transform not unimodular";
  IntMat out(r, n);
  for (long i = 0; i < r; ++i)
    for (long j = 0; j < n; ++j)
      // out row i = column i of U^{-1} = uinv column i / den (den = +-1)
      fmpz_divexact(out.Entry(i, j), uinv.Entry(j, i), den.raw());
  return out;
}

IntMat IntegerKernel(const IntMat &A) {
  const long m = A.Rows();
  const long n = A.Cols();
  if (n == 0)
    return {};
  if (m == 0) // whole space is the kernel
    return IntMat::Identity(n);
  // Row kernel of B = A^T: with H = U B in HNF and U unimodular, the rows of
  // U whose image in H is zero generate the FULL kernel lattice {v : v B = 0}
  // = {v : A v^T = 0} (saturated by unimodularity of U). In HNF the zero rows
  // are at the bottom.
  IntMat bt(n, m);
  fmpz_mat_transpose(bt.raw(), A.raw()); // bt = A^T
  IntMat h(n, m), u(n, n);
  // h = U*bt in HNF, u = U unimodular (so u's zero-image rows span ker A).
  fmpz_mat_hnf_transform(h.raw(), u.raw(), bt.raw());
  long r = n;
  while (r > 0 && h.IsZeroRow(r - 1))
    --r;
  IntMat kernel(n - r, n);
  for (long i = r; i < n; ++i)
    kernel.SetRow(i - r, u.RowVec(i));
  return kernel;
}

IntMat IntersectOrthogonal(const IntMat &B, const IntMat &C) {
  // A[i][j] = C[i] . B[j] = (C B^T)[i][j]; kernel coefficients t give
  // sum_j t_j B[j] orthogonal to every C[i].
  IntMat A(C.Rows(), B.Rows());
  IntMat bt(B.Cols(), B.Rows());
  fmpz_mat_transpose(bt.raw(), B.raw());    // bt = B^T
  fmpz_mat_mul(A.raw(), C.raw(), bt.raw()); // A = C B^T, A[i][j] = <C_i, B_j>
  IntMat coeffs = IntegerKernel(A);
  IntMat out(coeffs.Rows(), B.Cols());
  fmpz_mat_mul(out.raw(), coeffs.raw(),
               B.raw()); // out = coeffs * B (to ambient)
  return out;
}

IntMat FixedSublattice(const IntMat &B, const IntMat &sigma) {
  const long n = B.Cols();
  CHECK_EQ(sigma.Rows(), n);
  CHECK_EQ(sigma.Cols(), n);
  IntMat bs(B.Rows(), n);
  fmpz_mat_mul(bs.raw(), B.raw(), sigma.raw()); // bs = B * sigma
  // bs = t * B; CHECK-fails unless sigma maps the lattice into itself.
  return FixedSublatticeOfCoefficientMap(B, CoordinatesInBasis(B, bs));
}

IntMat FixedSublatticeOfCoefficientMap(const IntMat &B, const IntMat &t) {
  CHECK_EQ(t.Rows(), B.Rows());
  CHECK_EQ(t.Cols(), B.Rows());
  IntMat d(t.Rows(), t.Cols());
  fmpz_mat_one(d.raw());
  fmpz_mat_sub(d.raw(), t.raw(), d.raw()); // d = t - I
  IntMat dt(d.Cols(), d.Rows());
  fmpz_mat_transpose(dt.raw(), d.raw()); // dt = (t - I)^T
  const IntMat ker = IntegerKernel(dt);  // rows c with c * (t - I) = 0
  IntMat out(ker.Rows(), B.Cols());
  fmpz_mat_mul(out.raw(), ker.raw(), B.raw()); // out = ker * B (to ambient)
  return out;
}

RatMat RationalInverse(const IntMat &G) {
  const long n = G.Rows();
  CHECK_EQ(n, G.Cols());
  RatMat inv(n, n);
  if (n == 0)
    return inv;
  RatMat a(G);
  int ok = fmpq_mat_inv(inv.raw(), a.raw()); // inv = a^{-1} over Q
  CHECK(ok) << "RationalInverse: singular matrix";
  return inv;
}

IntMat CoordinatesInBasis(const IntMat &B, const IntMat &vecs) {
  IntMat out(vecs.Rows(), B.Rows());
  for (long i = 0; i < vecs.Rows(); ++i) {
    IntVec x;
    CHECK(TrySolveIntegerLinear(B, vecs.RowVec(i), &x))
        << "CoordinatesInBasis: vector not in integer span";
    out.SetRow(i, x);
  }
  return out;
}

bool TrySolveIntegerLinear(const IntMat &A, const IntVec &t, IntVec *x) {
  const long n = A.Rows();
  const long k = A.Cols();
  CHECK_EQ(t.size(), k);
  if (n == 0) {
    if (!t.IsZero())
      return false;
    *x = IntVec(0);
    return true;
  }
  // Fast path: square A. The rational solution of x A = t is unique, so an
  // integer solution exists iff den divides every entry of the Dixon /
  // multi-modular solution -- far cheaper than an HNF with transform at
  // dim 24/48. Singular square matrices fall through to the general path.
  //
  // (fmpz_mat_can_solve is deliberately NOT used for the non-square case: it
  // returns one rational particular solution, which can be non-integral even
  // though the affine solution space contains integer points whenever the
  // left kernel of A is nonzero -- exactly our underdetermined call sites.)
  if (n == k) {
    IntMat at(k, n);
    fmpz_mat_transpose(at.raw(), A.raw()); // at = A^T (solve at * x^T = t^T)
    IntMat b(k, 1);
    for (long j = 0; j < k; ++j)
      fmpz_set(b.Entry(j, 0), t.at(j)); // b = t as a column
    IntMat xs(n, 1);
    Int den;
    // xs / den = rational solution of at * (xs/den) = b.
    int nonsingular = fmpz_mat_solve(xs.raw(), den.raw(), at.raw(), b.raw());
    bool ok = false;
    if (nonsingular) {
      ok = true;
      IntVec res(n);
      for (long i = 0; i < n; ++i) {
        if (!fmpz_divisible(xs.Entry(i, 0), den.raw())) { // den | xs_i ?
          ok = false;
          break;
        }
        fmpz_divexact(res.at(i), xs.Entry(i, 0),
                      den.raw()); // res_i = xs_i / den
      }
      if (ok)
        *x = std::move(res);
    }
    if (nonsingular)
      return ok;
  }

  // H = U A in HNF. Solve y H = t by forward substitution over the pivot
  // rows with exact divisibility checks, then x = y U. Any residue left in
  // non-pivot columns means t is outside the row span.
  IntMat h(n, k), u(n, n);
  fmpz_mat_hnf_transform(h.raw(), u.raw(), A.raw()); // h = U A in HNF, u = U

  IntVec rem(t); // running residue t - (chosen pivots)
  IntVec y(n);   // pivot multipliers
  Int q;
  bool ok = true;
  for (long i = 0; i < n; ++i) {
    long p = -1;
    for (long j = 0; j < k; ++j)
      if (!fmpz_is_zero(h.Entry(i, j))) { // first nonzero = pivot column
        p = j;
        break;
      }
    if (p < 0)
      break; // zero rows from here on (HNF sorts them last)
    if (!fmpz_divisible(rem.at(p), h.Entry(i, p))) { // h[i][p] | rem[p] ?
      ok = false;
      break;
    }
    fmpz_divexact(q.raw(), rem.at(p), h.Entry(i, p)); // q = rem[p] / h[i][p]
    if (!fmpz_is_zero(q.raw())) {
      // rem -= q * H_row_i (clear this pivot column)
      _fmpz_vec_scalar_submul_fmpz(rem.data(), h.RowPtr(i), k, q.raw());
      fmpz_set(y.at(i), q.raw()); // y_i = q
    }
  }
  if (ok && !rem.IsZero())
    ok = false;
  if (ok) {
    IntVec res(n);
    for (long i = 0; i < n; ++i)
      if (!fmpz_is_zero(y.at(i)))
        // res += y_i * U_row_i, i.e. x = y U
        _fmpz_vec_scalar_addmul_fmpz(res.data(), u.RowPtr(i), n, y.at(i));
    *x = std::move(res);
  }
  return ok;
}

} // namespace antipode::linalg
