#include "sphere_packing/core/section_spec.h"

#include "sphere_packing/linalg/linalg.h"

#include "absl/log/check.h"

#include <utility>

namespace antipode::core {

// The dual basis of K inside U, in ambient scaled coordinates: points m_i with
// <m_i, k_j>_actual = delta_ij, i.e. m_i = scale * sum_l (G_K^{-1})_il K_l.
std::vector<RatVec> DualBasisRows(const IntMat &k_basis, const Int &scale) {
  const long k = k_basis.Rows();
  const long n = k_basis.Cols();
  RatMat gkinv = linalg::RationalInverse(linalg::Gram(k_basis));
  std::vector<RatVec> mdual;
  mdual.reserve(k);
  Rat coef, t; // reused scratch; accumulation stays in-place in each m
  for (long i = 0; i < k; ++i) {
    RatVec m(n);
    for (long l = 0; l < k; ++l) {
      // coef = scale * G_K^{-1}(i,l)
      fmpq_mul_fmpz(coef.raw(), gkinv.Entry(i, l), scale.raw());
      if (fmpq_is_zero(coef.raw())) // skip coef == 0
        continue;
      for (long d = 0; d < n; ++d) {
        if (fmpz_is_zero(k_basis.Entry(l, d))) // skip K(l,d) == 0
          continue;
        fmpq_mul_fmpz(t.raw(), coef.raw(),
                      k_basis.Entry(l, d));  // t = coef * K(l,d)
        fmpq_add(m.at(d), m.at(d), t.raw()); // m_d += t
      }
    }
    mdual.push_back(std::move(m));
  }
  return mdual;
}

std::vector<RatVec> ClusterToSPoints(const IntMat &k_basis, const Int &scale,
                                     const IntMat &cluster) {
  const long n = k_basis.Cols();
  const std::vector<RatVec> mdual = DualBasisRows(k_basis, scale);
  std::vector<RatVec> s(1, RatVec(n)); // u_0 = 0
  for (long i = 0; i < cluster.Rows(); ++i) {
    RatVec u(n);
    for (long j = 0; j < cluster.Cols(); ++j)
      if (!fmpz_is_zero(cluster.Entry(i, j)))      // skip y_ij == 0
        u.AddScaled(mdual[j], Rat(cluster(i, j))); // u += y_ij * m_j
    s.push_back(std::move(u));
  }
  return s;
}

PackingSpec MakeBareSectionSpec(const std::string &name,
                                const IntMat &lambda_basis, const Int &scale,
                                const Rat &mu, IntMat k_basis,
                                const Rat &expected_det_l,
                                const Factored &expected_delta2,
                                bool check_min_norm) {
  PackingSpec c;
  c.name = name;
  c.lambda_basis = lambda_basis;
  c.scale = scale;
  c.mu = mu;
  c.k_basis = std::move(k_basis);
  c.s_points = {RatVec(lambda_basis.Cols())}; // s = 1: the bare section L
  c.beta = 0;
  c.expected_det_l = expected_det_l;
  c.expected_delta2 = expected_delta2;
  c.check_min_norm = check_min_norm;
  return c;
}

} // namespace antipode::core
