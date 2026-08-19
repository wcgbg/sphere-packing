#include "sphere_packing/core/chlww25_sections.h"

#include "sphere_packing/core/realize_section.h"
#include "sphere_packing/core/section_spec.h"
#include "sphere_packing/lattices/leech.h"
#include "sphere_packing/linalg/linalg.h"

#include "absl/log/check.h"

#include <string>
#include <utility>
#include <vector>

namespace antipode::core {

namespace {

// S = {0} union the dual basis of K inside U: points m_i in M = K* with
// <m_i, k_j>_actual = delta_ij, in ambient scaled coordinates. This is the
// antipode set S (of size s = k+1) used throughout arXiv:2505.02394.
std::vector<RatVec> DualBasisSPoints(const IntMat &k_basis, const Int &scale) {
  std::vector<RatVec> s(1, RatVec(k_basis.Cols())); // u_0 = 0
  for (RatVec &m : DualBasisRows(k_basis, scale))
    s.push_back(std::move(m));
  return s;
}

// Common tail for a Leech section: given the realized k-basis, attach the
// antipode set and the paper's expected det L and center density.
PackingSpec FinishLeechSection(const std::string &name, const IntMat &k_basis,
                               const Rat &beta, const Rat &det_l,
                               const Factored &delta2) {
  PackingSpec c;
  c.name = name;
  c.lambda_basis = lattices::LeechBasis();
  c.scale = 8;
  c.mu = 4;
  c.k_basis = k_basis;
  c.s_points = DualBasisSPoints(k_basis, c.scale);
  c.beta = beta;
  c.expected_det_l = det_l;
  c.expected_delta2 = delta2;
  // The paper reports no kissing number for these, and the base-sphere
  // neighbour count is only the true kissing number when every nonzero S-point
  // has norm exactly beta (which fails when the dual basis has sub-beta
  // vectors, e.g. dims 19 and 21), so it is left uncomputed rather than
  // reported unverified.
  return c;
}

// Common tail for a P48 section built from a hardcoded (harvested) k-basis. The
// Gram matrix is re-checked here so corrupted data fails loudly rather than as
// a downstream density mismatch.
PackingSpec FinishP48Section(const lattices::P48Lattice &p48,
                             const std::string &name, const IntMat &k_basis,
                             const IntMat &gram_actual, const Rat &beta,
                             const Rat &det_l, const Factored &delta2) {
  CHECK(linalg::Gram(k_basis) == linalg::ScaleGram(gram_actual, p48.scale))
      << name << ": harvested k-basis has the wrong Gram matrix";
  PackingSpec c;
  c.name = name;
  c.lambda_basis = p48.basis;
  c.scale = p48.scale;
  c.mu = 6;
  c.k_basis = k_basis;
  c.s_points = DualBasisSPoints(k_basis, c.scale);
  c.beta = beta;
  c.expected_det_l = det_l;
  c.expected_delta2 = delta2;
  c.check_min_norm = false; // BuildP48 already established min norm 6
  return c;
}

} // namespace

std::vector<PackingSpec> MakeChlww25LeechSections() {
  const std::vector<IntVec> &pool = lattices::LeechMinimalVectors();
  const IntMat &lam = lattices::LeechBasis();

  // Dimension 23: K = [6], realized by a single norm-6 Leech vector (scaled
  // 48).
  Factored d23 = Factored::PrimePower(23, 23); // 23^23 / (2^68 3^24)
  d23 /= Factored::PrimePower(2, 68);
  d23 /= Factored::PrimePower(3, 24);
  IntVec v23 = FindPairSum(pool, Int(48));
  CHECK(!v23.empty()) << "dim 23: no norm-6 vector found";
  PackingSpec a23 = FinishLeechSection("A23", IntMat::FromRows({v23}),
                                       Rat(1, 6), Rat(6), d23);

  // Dimension 21: K = [[4,-2,-1],[-2,4,-1],[-1,-1,4]].
  Factored d21 = Factored::PrimePower(43, 21); // 43^21 / (2^82 3^23)
  d21 /= Factored::PrimePower(2, 82);
  d21 /= Factored::PrimePower(3, 23);
  IntMat k21 = FindSectionInPool(
      pool, linalg::ScaleGram({{4, -2, -1}, {-2, 4, -1}, {-1, -1, 4}}, Int(8)),
      lam,
      /*max_start=*/1);
  CHECK(!k21.Empty()) << "dim 21: failed to realize K";
  PackingSpec a21 = FinishLeechSection("A21", k21, Rat(5, 12), Rat(36), d21);

  // Dimension 20: K = 5 I - J (4x4).
  Factored d20 = Factored::PrimePower(3, 40); // 3^40 / (2^20 5^21)
  d20 /= Factored::PrimePower(2, 20);
  d20 /= Factored::PrimePower(5, 21);
  IntMat k20 = FindSectionInPool(
      pool,
      linalg::ScaleGram(
          {{4, -1, -1, -1}, {-1, 4, -1, -1}, {-1, -1, 4, -1}, {-1, -1, -1, 4}},
          Int(8)),
      lam, /*max_start=*/1);
  CHECK(!k20.Empty()) << "dim 20: failed to realize K";
  PackingSpec a20 = FinishLeechSection("A20", k20, Rat(2, 5), Rat(125), d20);

  // Dimension 19: K = M^{-1} for the paper's 5x5 matrix M.
  Factored d19 = Factored::PrimePower(13, 19); // 13^19 / (3^18 5^21)
  d19 /= Factored::PrimePower(3, 18);
  d19 /= Factored::PrimePower(5, 21);
  IntMat k19 = FindSectionInPool(pool,
                                 linalg::ScaleGram({{4, 0, 0, -1, -1},
                                                    {0, 4, 0, -2, -1},
                                                    {0, 0, 4, -1, -2},
                                                    {-1, -2, -1, 4, 0},
                                                    {-1, -1, -2, 0, 4}},
                                                   Int(8)),
                                 lam, /*max_start=*/1);
  CHECK(!k19.Empty()) << "dim 19: failed to realize K";
  PackingSpec a19 = FinishLeechSection("A19", k19, Rat(8, 15), Rat(300), d19);

  return {a23, a21, a20, a19};
}

std::vector<PackingSpec>
MakeChlww25P48Sections(const lattices::P48Lattice &p48) {
  // Section vectors (P48p, units 1/(2 sqrt 3)) harvested once by an offline
  // pool search; their Gram matrices are re-verified below
  // and by BuildPacking on every run.
  IntMat k47 = {
      {2,  0, 2,  0,  0, 0, -2, 2, 0, 0, 0,  -2, -2, 0, -2, 0,
       2,  0, -2, 0,  2, 0, 0,  2, 0, 0, -2, -2, 0,  0, -2, -2,
       -2, 0, 0,  -4, 2, 2, 0,  0, 0, 0, -2, 0,  -2, 0, 0,  0},
  };
  IntMat k45 = {
      {2,  0, 0,  0,  0, 0, 0, 2, 0, 0, 0, -2, 0, 0, 0, 0,
       0,  0, -2, 0,  0, 0, 0, 2, 0, 0, 0, -4, 0, 2, 2, -2,
       -2, 0, -2, -2, 2, 2, 0, 2, 0, 0, 0, 0,  0, 0, 0, 0},
      {0, 0, 2, 0,  0, 0, -2, 0,  0, 0, 0,  0, -2, 0,  -2, 0,
       2, 0, 0, 0,  2, 0, 0,  0,  0, 0, -2, 2, 0,  -2, -4, 0,
       0, 0, 2, -2, 0, 0, 0,  -2, 0, 0, -2, 0, -2, 0,  0,  0},
      {0,  2, -2, 0, 0,  0, 0, -4, 0,  -2, 0, 0, 0, 0, 2, 0,
       -2, 0, 0,  2, 0,  0, 0, -2, 0,  0,  2, 0, 0, 0, 0, 2,
       0,  0, 0,  2, -2, 0, 0, 0,  -2, 0,  0, 0, 2, 0, 0, 2},
  };
  IntMat k44 = {
      {2,  0, 0,  0,  0, 0, 0, 2, 0, 0, 0, -2, 0, 0, 0, 0,
       0,  0, -2, 0,  0, 0, 0, 2, 0, 0, 0, -4, 0, 2, 2, -2,
       -2, 0, -2, -2, 2, 2, 0, 2, 0, 0, 0, 0,  0, 0, 0, 0},
      {0, 0, 2, 0,  0, 0, -2, 0,  0, 0, 0,  0, -2, 0,  -2, 0,
       2, 0, 0, 0,  2, 0, 0,  0,  0, 0, -2, 2, 0,  -2, -4, 0,
       0, 0, 2, -2, 0, 0, 0,  -2, 0, 0, -2, 0, -2, 0,  0,  0},
      {1,  1,  1,  -1, -1, -1, 1,  -1, 1,  -1, 1, 3,  1,  -1, 1, -1,
       -1, -1, 1,  1,  -1, 1,  -1, -1, -1, 1,  1, 1,  -1, -1, 1, 1,
       1,  -1, -3, 1,  -1, 1,  1,  1,  -1, -1, 3, -1, -1, 1,  1, 1},
      {-2, -2, -2, 0,  2, 0,  2, 0, 0, 2, 0, -2, 0, 2, 0,  0,
       0,  0,  0,  -2, 0, 0,  0, 0, 0, 0, 0, 2,  2, 0, 2,  0,
       0,  0,  0,  0,  0, -4, 0, 0, 2, 0, 0, 0,  0, 0, -2, 0},
  };

  Factored d47 = Factored::PrimePower(47, 47); // 47^47 / 2^236
  d47 /= Factored::PrimePower(2, 236);

  Factored d45 = Factored::PrimePower(23, 45); // 23^45 / 2^183
  d45 /= Factored::PrimePower(2, 183);

  Factored d44 = Factored::PrimePower(157, 44); // 157^44 / (2^44 5^43 11^46)
  d44 /= Factored::PrimePower(2, 44);
  d44 /= Factored::PrimePower(5, 43);
  d44 /= Factored::PrimePower(11, 46);

  IntMat g47 = {{8}};
  IntMat g45 = {{6, -2, -2}, {-2, 6, -2}, {-2, -2, 6}};
  IntMat g44 = {
      {6, -2, -1, -1}, {-2, 6, -2, -1}, {-1, -2, 6, -2}, {-1, -1, -2, 6}};

  return {
      FinishP48Section(p48, "A47", k47, g47, Rat(1, 8), Rat(8), d47),
      FinishP48Section(p48, "A45", k45, g45, Rat(1, 4), Rat(128), d45),
      FinishP48Section(p48, "A44", k44, g44, Rat(16, 55), Rat(605), d44),
  };
}

} // namespace antipode::core
