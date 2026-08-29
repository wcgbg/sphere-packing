#include "sphere_packing/lattices/p48nm.h"

#include "sphere_packing/base/exact.h"
#include "sphere_packing/linalg/lattice_ops.h"
#include "sphere_packing/linalg/linalg.h"

#include "gtest/gtest.h"

namespace antipode::lattices {
namespace {

TEST(P48nm, CatalogueGramInvariants) {
  // Symmetry, even diagonal and det 1 are CHECK-enforced inside the
  // accessors; reaching here at all means they passed.
  for (const IntMat *g : {&P48nCatalogueGram(), &P48mCatalogueGram()}) {
    ASSERT_EQ(g->Rows(), 48);
    ASSERT_EQ(g->Cols(), 48);
    // Both catalogue bases mix minimal (norm 6) and norm-8 vectors; a norm-6
    // row must exist (the witness the build check relies on).
    bool has6 = false;
    for (int i = 0; i < 48; ++i) {
      const Int d = (*g)(i, i);
      EXPECT_TRUE(d == Int(6) || d == Int(8)) << "row " << i;
      has6 = has6 || d == Int(6);
    }
    EXPECT_TRUE(has6);
  }
}

void CheckBuilt(const Extremal48 &lat, const IntMat &g) {
  ASSERT_EQ(lat.basis.Rows(), 48);
  ASSERT_EQ(lat.basis.Cols(), 48);
  // scale = 6 c^2 by construction.
  EXPECT_TRUE(lat.scale % Int(6) == Int(0)) << lat.name;
  // BuildP48n/BuildP48m CHECK Gram(basis) == scale * G internally; verify the
  // headline consequences independently: unimodular in actual units, and the
  // rows' norms match the catalogue diagonal (norm-6 rows are minimal-vector
  // witnesses).
  EXPECT_TRUE(linalg::Det(linalg::Gram(lat.basis)) == IPow(lat.scale, 48))
      << lat.name;
  for (int i = 0; i < 48; ++i)
    EXPECT_TRUE(Norm2(lat.basis.RowVec(i)) == g(i, i) * lat.scale)
        << lat.name << " row " << i;
}

TEST(P48nm, P48nBasisRealizesCatalogueGram) {
  CheckBuilt(BuildP48n(), P48nCatalogueGram());
}

TEST(P48nm, P48mBasisRealizesCatalogueGram) {
  CheckBuilt(BuildP48m(), P48mCatalogueGram());
}

// No fast short-vector probe here: even a small-budget ProbeShortVector must
// StrongReduce the two scale-96 dim-48 bases first (~4 min of BKZ-40), which
// dwarfs every other test in the suite. The probe lives in p48nm_probe_test
// (manual), mirroring the P48p/P48q and Gamma72 trust models.

// The embedded order-3 automorphism of P48n: preserves the catalogue Gram,
// has order exactly 3 and a 16-dimensional fixed space (all CHECKed by the
// accessor), and its fixed lattice in the coordinatized P48n is 3-elementary
// of determinant 3^16 (the E8 + E8 structure is checked in
// core/chain_sections_test).
TEST(P48nm, P48nOrder3Automorphism) {
  const IntMat &h = P48nOrder3Automorphism();
  ASSERT_EQ(h.Rows(), 48);
  const Extremal48 p48n = BuildP48n();
  const IntMat f = linalg::FixedSublatticeOfCoefficientMap(p48n.basis, h);
  ASSERT_EQ(f.Rows(), 16);
  const IntMat g = linalg::ActualGram(f, p48n.scale);
  EXPECT_EQ(linalg::Det(g), IPow(Int(3), 16));
  for (int i = 0; i < 16; ++i)
    for (int j = 0; j < 16; ++j)
      EXPECT_EQ(g(i, j) % Int(3), Int(0));
}

} // namespace
} // namespace antipode::lattices
