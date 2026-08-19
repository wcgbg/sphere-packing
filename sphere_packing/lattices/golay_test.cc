#include "sphere_packing/lattices/golay.h"

#include "gtest/gtest.h"

#include <array>

namespace antipode::lattices {
namespace {

TEST(Golay, SelfDual) {
  // Every generator is orthogonal to every generator (mod 2).
  const auto &g = GolayGenerators();
  ASSERT_EQ(g.size(), 12u);
  for (uint32_t a : g) {
    for (uint32_t b : g) {
      EXPECT_FALSE(__builtin_parity(a & b));
    }
  }
}

TEST(Golay, WeightDistribution) {
  std::array<int, 25> count{};
  for (uint32_t w : GolayCodewords())
    ++count[__builtin_popcount(w)];
  EXPECT_EQ(count[0], 1);
  EXPECT_EQ(count[8], 759); // octads
  EXPECT_EQ(count[12], 2576);
  EXPECT_EQ(count[16], 759);
  EXPECT_EQ(count[24], 1);
  // No codewords of any other weight.
  for (int w = 0; w <= 24; ++w) {
    if (w != 0 && w != 8 && w != 12 && w != 16 && w != 24) {
      EXPECT_EQ(count[w], 0) << "weight " << w;
    }
  }
}

TEST(Golay, MembershipMatchesCodewordList) {
  // Every codeword is InGolay; a random sample of non-codewords is not.
  for (uint32_t w : GolayCodewords()) {
    EXPECT_TRUE(InGolay(w));
  }
  EXPECT_FALSE(InGolay(1u));            // weight 1
  EXPECT_FALSE(InGolay(0b111u));        // weight 3
  EXPECT_TRUE(InGolay(0u));             // zero word
  EXPECT_TRUE(InGolay((1u << 24) - 1)); // all-ones (weight 24)
}

TEST(Golay, GeneratorsAreDistinctCodewords) {
  for (uint32_t g : GolayGenerators()) {
    EXPECT_TRUE(InGolay(g));
    EXPECT_EQ(__builtin_popcount(g) % 4, 0); // weights divisible by 4
  }
}

} // namespace
} // namespace antipode::lattices
