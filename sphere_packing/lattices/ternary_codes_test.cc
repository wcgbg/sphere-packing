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

} // namespace
} // namespace antipode::lattices
