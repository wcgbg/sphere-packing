#include "sphere_packing/linalg/saturation.h"

#include "sphere_packing/linalg/lattice_ops.h"
#include "sphere_packing/linalg/linalg.h"

#include "absl/log/check.h"

namespace antipode::linalg {

LatticeSaturator::LatticeSaturator(const IntMat &lambda)
    : lambda_(lambda), adj_(Adjugate(lambda)), det_(Det(lambda)) {}

IntMat LatticeSaturator::Saturate(const IntMat &tuple) const {
  const long n = lambda_.Rows();
  CHECK_EQ(tuple.Cols(), n);
  // c = tuple * lambda^{-1}: the tuple rows' integer coefficients in the
  // lambda basis. Integral exactly because the rows are lattice vectors.
  IntMat c(tuple.Rows(), n);
  fmpz_mat_mul(c.raw(), tuple.raw(),
               adj_.raw()); // c = tuple * adj = det * coeffs
  for (long i = 0; i < c.Rows(); ++i)
    for (long j = 0; j < n; ++j) {
      CHECK(fmpz_divisible(c.Entry(i, j), det_.raw())) // det | c_ij ?
          << "LatticeSaturator: tuple row not in the lattice";
      fmpz_divexact(c.Entry(i, j), c.Entry(i, j), det_.raw()); // c_ij /= det
    }
  const IntMat sat_coeff = SaturateRowSpan(c);
  IntMat sat(sat_coeff.Rows(), n);
  if (sat.Rows() == 0)
    return sat;
  fmpz_mat_mul(sat.raw(), sat_coeff.raw(), lambda_.raw()); // back to ambient
  return sat;
}

IntMat LatticeSaturator::SaturateReduced(const IntMat &tuple) const {
  // The order SaturateRowSpan -> * lambda -> LLLReduce is load-bearing:
  // reducing before mapping back to ambient coordinates gives a different
  // basis, and fplll is deterministic but not canonical.
  IntMat sat = Saturate(tuple);
  if (sat.Rows() == 0)
    return sat;
  return LLLReduce(sat);
}

IntMat SaturateSection(const IntMat &lambda, const IntMat &tuple) {
  return LatticeSaturator(lambda).Saturate(tuple);
}

bool IsSaturatedSection(const IntMat &vecs, const RatMat &lam_inv) {
  const long k = vecs.Rows();
  const long n = lam_inv.Rows();
  RatMat vq(vecs); // k x vecs.Cols()
  RatMat coords(k, n);
  // coords = vecs * Lambda^{-1}
  fmpq_mat_mul(coords.raw(), vq.raw(), lam_inv.raw());
  IntMat coords_t(n, k); // n x k: column i = coords of vecs[i]
  bool integral = true;
  for (long i = 0; integral && i < k; ++i)
    for (long a = 0; a < n; ++a) {
      if (!fmpz_is_one(fmpq_denref(coords.Entry(i, a)))) { // denominator == 1 ?
        integral = false; // vec not in Lambda (never for pool vectors)
        break;
      }
      // coords_t(a,i) = numerator of coords(i,a) (denominator is 1)
      fmpz_set(coords_t.Entry(a, i), fmpq_numref(coords.Entry(i, a)));
    }
  return integral && Det(HermiteBasis(coords_t)) == Int(1);
}

} // namespace antipode::linalg
