// The closed-form head of the chain realized in P48p, P48q and P48n: the
// order-3 fixed lattice is sqrt(3)(E8 + E8), and the sections K6 < K7 < K8
// cut from it verify exactly -- det L = det K (Thm 4), the delta^2 literals,
// minimal distance 6. Rows 0..k-1 of the seed's E8 basis span K_k, so the
// chain's nesting is checked here too.
#include "sphere_packing/base/exact.h"
#include "sphere_packing/core/chain_sections.h"
#include "sphere_packing/core/packing.h"
#include "sphere_packing/lattices/p48nm.h"
#include "sphere_packing/lattices/p48pq.h"
#include "sphere_packing/lattices/ternary_codes.h"
#include "sphere_packing/linalg/linalg.h"

#include "gtest/gtest.h"

namespace antipode::core {
namespace {

void CheckAmbient(const lattices::P48Lattice &p48) {
  const ChainSeed seed = BuildChainSeed(p48);
  EXPECT_EQ(seed.fixed.Rows(), 16);
  EXPECT_EQ(linalg::Det(linalg::ActualGram(seed.fixed, p48.scale)),
            IPow(Int(3), 16));
  EXPECT_EQ(seed.roots.a.size(), 240u);
  EXPECT_EQ(seed.roots.b.size(), 240u);
  // The two E8 factors are orthogonal.
  for (const IntVec &x : seed.roots.a)
    EXPECT_EQ(Dot(x, seed.roots.b[0]), Int(0));
  for (int k = 6; k <= 8; ++k)
    EXPECT_EQ(linalg::Gram(ChainBasis(seed, k)),
              linalg::ScaleGram(ChainGram(k), p48.scale))
        << "k=" << k;

  // K6 < K7 < K8 as row prefixes of one matrix, with Theorem 4's
  // determinants: this is the chain's nesting, checked structurally.
  for (int k = 6; k <= 8; ++k) {
    const IntMat basis = ChainBasis(seed, k);
    ASSERT_EQ(basis.Rows(), k);
    for (int i = 0; i < k; ++i)
      EXPECT_EQ(basis.RowVec(i), seed.e8_basis.RowVec(i)) << "k=" << k;
  }
  CheckChainNesting(ChainBasis(seed, 8), p48.scale);

  std::vector<PackingSpec> secs = MakeChainSections(p48, seed);
  ASSERT_EQ(secs.size(), 3u);
  struct Expected {
    int l;
    long s;
    Rat det_l;
    Rat min_dist2;
    std::string delta_sqrt;
  };
  const std::vector<Expected> exp = {
      {42, 1, Rat(2187), Rat(6), "3^17.5 / (2^21)"},
      {41, 1, Rat(4374), Rat(6), "3^17 / (2^21)"},
      {40, 1, Rat(6561), Rat(6), "3^16 / (2^20)"},
  };
  for (size_t i = 0; i < exp.size(); ++i) {
    const Packing r = BuildPacking(secs[i]);
    EXPECT_EQ(r.l, exp[i].l) << "section " << i;
    EXPECT_EQ(r.s, exp[i].s) << "section " << i;
    EXPECT_EQ(r.det_l, exp[i].det_l) << "section " << i;
    EXPECT_TRUE(r.det_l_matches) << "section " << i << " (Thm-4 cross-check)";
    EXPECT_EQ(r.delta2.ToStringSqrt(), exp[i].delta_sqrt) << "section " << i;
    EXPECT_TRUE(r.delta2_matches) << "section " << i;
    EXPECT_EQ(r.min_dist2, exp[i].min_dist2) << "section " << i;
    EXPECT_TRUE(r.all_match) << "section " << i;
  }
}

TEST(ChainSections, P48pDims42To40) {
  CheckAmbient(lattices::BuildP48(lattices::PlessSymmetryCode(), "P48p"));
}

TEST(ChainSections, P48qDims42To40) {
  CheckAmbient(lattices::BuildP48(lattices::ExtendedQrCode(), "P48q"));
}

TEST(ChainSections, P48nDims42To40) {
  const lattices::Extremal48 p48n = lattices::BuildP48n();
  CheckAmbient(lattices::P48Lattice{p48n.name, p48n.basis, p48n.scale});
}

} // namespace
} // namespace antipode::core
