#include "sphere_packing/lattices/ternary_codes.h"

#include "gtest/gtest.h"

namespace antipode::lattices {
namespace {

TEST(TernaryCodes, PlessIsSelfDual) {
  F3Matrix g = PlessSymmetryCode();
  ASSERT_EQ(g.size(), 24u);
  ASSERT_EQ(g[0].size(), 48u);
  EXPECT_EQ(F3Rank(g), 24);
  EXPECT_TRUE(IsSelfDualTernary(g));
}

TEST(TernaryCodes, ExtendedQrIsSelfDual) {
  F3Matrix g = ExtendedQrCode();
  ASSERT_EQ(g.size(), 24u);
  ASSERT_EQ(g[0].size(), 48u);
  EXPECT_EQ(F3Rank(g), 24);
  EXPECT_TRUE(IsSelfDualTernary(g));
}

TEST(TernaryCodes, RankHelper) {
  // Rank over F3: {(1,1,1),(0,1,2),(1,2,0)} -- third row = first + second.
  F3Matrix m = {{1, 1, 1}, {0, 1, 2}, {1, 2, 0}};
  EXPECT_EQ(F3Rank(m), 2);
  EXPECT_EQ(F3Rank({{1, 0}, {0, 1}}), 2);
  EXPECT_EQ(F3Rank({{1, 2}, {2, 1}}), 1); // second row = 2 * first (mod 3)
}

TEST(TernaryCodes, MonomialBasics) {
  // x -> y with y[perm[i]] = sign[perm[i]] x[i]: a 3-cycle with one sign.
  MonomialMap m{{1, 2, 0}, {1, -1, 1}};
  EXPECT_EQ(ApplyMonomial(m, {1, 2, 0}), (std::vector<int>{0, 2, 2}));
  EXPECT_EQ(ApplyMonomial(m, {1, 1, 1}), (std::vector<int>{1, 2, 1}));
  EXPECT_FALSE(IsIdentityMonomial(m));
  MonomialMap m3 = ComposeMonomial(ComposeMonomial(m, m), m);
  // perm^3 = id, sign product around the cycle is -1, so m^3 = -id.
  EXPECT_EQ(m3.perm, (std::vector<int>{0, 1, 2}));
  EXPECT_EQ(m3.sign, (std::vector<int>{-1, -1, -1}));
  EXPECT_FALSE(IsIdentityMonomial(m3));
  EXPECT_TRUE(IsIdentityMonomial(ComposeMonomial(m3, m3)));
  EXPECT_EQ(MonomialCycles(m), (std::vector<std::vector<int>>{{0, 1, 2}}));
  MonomialMap swap{{1, 0, 2}, {1, 1, 1}};
  EXPECT_EQ(MonomialCycles(swap), (std::vector<std::vector<int>>{{0, 1}, {2}}));
}

TEST(TernaryCodes, PreservesCodeCanFail) {
  F3Matrix g = PlessSymmetryCode();
  MonomialMap id;
  for (int i = 0; i < 48; ++i) {
    id.perm.push_back(i);
    id.sign.push_back(1);
  }
  EXPECT_TRUE(PreservesCode(g, id));
  MonomialMap flipped = id;
  flipped.sign[5] = -1; // negating one coordinate is not a code automorphism
  EXPECT_FALSE(PreservesCode(g, flipped));
  MonomialMap swapped = id;
  std::swap(swapped.perm[3], swapped.perm[4]); // nor a random transposition
  EXPECT_FALSE(PreservesCode(g, swapped));
}

// The sign formula is a formula, not one lucky instance: several PSL2(23)
// elements (each CHECKed for Paley equivariance inside the constructor) all
// preserve the code, and compose consistently.
TEST(TernaryCodes, PlessMoebiusElementsPreserveCode) {
  F3Matrix g = PlessSymmetryCode();
  const MonomialMap shift = PlessMoebiusMonomial(1, 1, 0, 1); // x -> x + 1
  const MonomialMap inv = PlessMoebiusMonomial(0, 22, 1, 0);  // x -> -1/x
  const MonomialMap sq = PlessMoebiusMonomial(5, 0, 0, 14);   // x -> 25x=2x
  for (const MonomialMap *m : {&shift, &inv, &sq})
    EXPECT_TRUE(PreservesCode(g, *m));
  // x -> x + 1 fixes infinity (slots 0 and 24) and moves everything else.
  EXPECT_EQ(shift.perm[0], 0);
  EXPECT_EQ(shift.perm[24], 24);
  EXPECT_EQ(shift.perm[1], 2);
  // Translation has order 23; inversion has order 2.
  MonomialMap p = shift;
  for (int k = 1; k < 23; ++k)
    p = ComposeMonomial(p, shift);
  EXPECT_TRUE(IsIdentityMonomial(p));
  // The signed lift of PSL2(23) is defined up to a global sign: x -> -1/x
  // squares to -identity (every sign -1, permutation trivial).
  const MonomialMap inv2 = ComposeMonomial(inv, inv);
  for (int i = 0; i < 48; ++i) {
    EXPECT_EQ(inv2.perm[i], i);
    EXPECT_EQ(inv2.sign[i], -1);
  }
  EXPECT_TRUE(PreservesCode(g, ComposeMonomial(shift, inv)));
}

TEST(TernaryCodes, PlessOrder3Automorphism) {
  const MonomialMap m = PlessOrder3Automorphism();
  ASSERT_EQ(m.perm.size(), 48u);
  EXPECT_TRUE(PreservesCode(PlessSymmetryCode(), m));
  // Order exactly 3.
  const MonomialMap m2 = ComposeMonomial(m, m);
  EXPECT_FALSE(IsIdentityMonomial(m));
  EXPECT_FALSE(IsIdentityMonomial(m2));
  EXPECT_TRUE(IsIdentityMonomial(ComposeMonomial(m2, m)));
  // x -> -1/(x+1): infinity -> 0 -> 22 -> infinity, i.e. slots 0 -> 1 -> 23 ->
  // 0.
  EXPECT_EQ(m.perm[0], 1);
  EXPECT_EQ(m.perm[1], 23);
  EXPECT_EQ(m.perm[23], 0);
  // Fixed-point free: sixteen 3-cycles, each with sign product +1, so the
  // fixed space of the signed permutation on R^48 has dimension 16.
  const std::vector<std::vector<int>> cycles = MonomialCycles(m);
  ASSERT_EQ(cycles.size(), 16u);
  for (int i = 0; i < 48; ++i)
    EXPECT_NE(m.perm[i], i);
  for (const std::vector<int> &c : cycles) {
    EXPECT_EQ(c.size(), 3u);
    int prod = 1;
    for (int slot : c)
      prod *= m.sign[slot];
    EXPECT_EQ(prod, 1);
  }
  // Both halves carry the same signed permutation.
  for (int s = 0; s < 24; ++s) {
    EXPECT_EQ(m.perm[24 + s], 24 + m.perm[s]);
    EXPECT_EQ(m.sign[24 + s], m.sign[s]);
  }
}

// The generic F3 sign solver reproduces the Paley-formula signs of the Pless
// automorphisms (up to the global sign), and rejects a non-automorphism.
TEST(TernaryCodes, SignSolverMatchesPaleyFormula) {
  const F3Matrix g = PlessSymmetryCode();
  for (const MonomialMap &m :
       {PlessOrder3Automorphism(), PlessMoebiusMonomial(0, 22, 1, 0)}) {
    const std::optional<MonomialMap> solved =
        MonomialSignsForPermutation(g, m.perm);
    ASSERT_TRUE(solved.has_value());
    const int flip = solved->sign[47] * m.sign[47];
    for (int i = 0; i < 48; ++i)
      EXPECT_EQ(solved->sign[i], flip * m.sign[i]) << i;
  }
  std::vector<int> id(48);
  for (int i = 0; i < 48; ++i)
    id[i] = i;
  std::swap(id[3], id[4]);
  EXPECT_FALSE(MonomialSignsForPermutation(g, id).has_value());
}

TEST(TernaryCodes, QrMoebiusElementsPreserveCode) {
  const F3Matrix g = ExtendedQrCode();
  const MonomialMap shift = QrMoebiusMonomial(1, 1, 0, 1); // x -> x + 1
  const MonomialMap inv = QrMoebiusMonomial(0, 46, 1, 0);  // x -> -1/x
  const MonomialMap sq = QrMoebiusMonomial(2, 0, 0, 24);   // x -> 4x
  for (const MonomialMap *m : {&shift, &inv, &sq})
    EXPECT_TRUE(PreservesCode(g, *m));
  // The cyclic shift: coordinate j -> j + 1, infinity (47) fixed, all +.
  EXPECT_EQ(shift.perm[46], 0);
  EXPECT_EQ(shift.perm[47], 47);
  EXPECT_EQ(shift.perm[5], 6);
  // Inversion swaps 0 and infinity, and squares to +-identity.
  EXPECT_EQ(inv.perm[0], 47);
  EXPECT_EQ(inv.perm[47], 0);
  const MonomialMap inv2 = ComposeMonomial(inv, inv);
  for (int i = 0; i < 48; ++i) {
    EXPECT_EQ(inv2.perm[i], i);
    EXPECT_EQ(inv2.sign[i], inv2.sign[0]);
  }
}

TEST(TernaryCodes, QrOrder3Automorphism) {
  const MonomialMap m = QrOrder3Automorphism();
  ASSERT_EQ(m.perm.size(), 48u);
  EXPECT_TRUE(PreservesCode(ExtendedQrCode(), m));
  const MonomialMap m2 = ComposeMonomial(m, m);
  EXPECT_FALSE(IsIdentityMonomial(m));
  EXPECT_FALSE(IsIdentityMonomial(m2));
  EXPECT_TRUE(IsIdentityMonomial(ComposeMonomial(m2, m)));
  // x -> -1/(x+1): infinity -> 0 -> 46 -> infinity.
  EXPECT_EQ(m.perm[47], 0);
  EXPECT_EQ(m.perm[0], 46);
  EXPECT_EQ(m.perm[46], 47);
  const std::vector<std::vector<int>> cycles = MonomialCycles(m);
  ASSERT_EQ(cycles.size(), 16u);
  for (const std::vector<int> &c : cycles) {
    EXPECT_EQ(c.size(), 3u);
    int prod = 1;
    for (int slot : c)
      prod *= m.sign[slot];
    EXPECT_EQ(prod, 1);
  }
}

} // namespace
} // namespace antipode::lattices
