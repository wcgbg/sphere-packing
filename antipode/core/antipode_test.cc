#include "antipode/core/antipode.h"

#include "antipode/base/exact.h"
#include "antipode/core/constructions.h"

#include "gtest/gtest.h"

namespace antipode {
namespace {

TEST(Antipode, V20) {
  Result r = RunConstruction(MakeV20());
  EXPECT_EQ(r.l, 20);
  EXPECT_EQ(r.s, 4);
  EXPECT_EQ(r.det_l, Rat(64));
  EXPECT_TRUE(r.det_l_matches);
  EXPECT_EQ(r.min_dist2, Rat(7, 2)); // mu - beta = 4 - 1/2
  // delta^2 = 7^20 / 2^62, delta = 7^10 / 2^31 ~ 0.13154.
  EXPECT_EQ(r.delta2.ToRat(), Rat(IPow(Int(7), 20), IPow(Int(2), 62)));
  EXPECT_EQ(r.delta2.ToStringSqrt(), "7^10 / (2^31)");
  EXPECT_TRUE(r.delta2_matches);
  EXPECT_NEAR(r.delta, 0.13154, 1e-4);
  EXPECT_EQ(r.kissing, 15360);
  EXPECT_TRUE(r.kissing_matches);
  EXPECT_TRUE(r.ok);
}

TEST(Antipode, V22) {
  Result r = RunConstruction(MakeV22());
  EXPECT_EQ(r.l, 22);
  EXPECT_EQ(r.s, 3);
  EXPECT_EQ(r.det_l, Rat(12));
  EXPECT_TRUE(r.det_l_matches);
  EXPECT_EQ(r.min_dist2, Rat(11, 3)); // mu - beta = 4 - 1/3
  // delta^2 = 11^22 / (2^46 3^21), delta = 11^11 / (2^23 3^10.5) ~ 0.33255.
  EXPECT_EQ(r.delta2.ToStringSqrt(), "11^11 / (2^23 * 3^10.5)");
  EXPECT_TRUE(r.delta2_matches);
  EXPECT_NEAR(r.delta, 0.33255, 1e-4);
  EXPECT_EQ(r.kissing, 41472);
  EXPECT_TRUE(r.kissing_matches);
  EXPECT_TRUE(r.ok);
}

} // namespace
} // namespace antipode
