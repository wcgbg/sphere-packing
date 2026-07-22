// M9a: the Cor. 8 baseline complements realized in P48p -- the current
// dim 43 and 42 records as bare sections (s = 1). Verifies exact det L
// (972, 2916), exact delta^2 against hardcoded strings (never a "ties the
// record" relation, which would rot when a new record is adopted), the
// minimal distance mu = 6, and -- via det_l_matches, since expected_det_l is
// det K -- the Thm-4 cross-check det L == det K. The deeper k = 7..9
// complements (multi-minute) live in cor8_deep_test (manual).
#include "antipode/base/exact.h"
#include "antipode/core/antipode.h"
#include "antipode/core/constructions.h"
#include "antipode/lattices/p48pq.h"
#include "antipode/lattices/ternary_codes.h"

#include "gtest/gtest.h"

namespace antipode {
namespace {

TEST(Cor8Sections, P48pDims43And42) {
  P48Lattice p48 = BuildP48(PlessSymmetryCode(), "P48p");
  std::vector<Construction> secs = MakeCor8P48Sections(p48);
  ASSERT_GE(secs.size(), 2u);

  struct Expected {
    int l = 0;
    Rat det_l;
    std::string delta_sqrt;
  };
  const std::vector<Expected> exp = {
      {43, Rat(972), "3^19 / (2^22.5)"},
      {42, Rat(2916), "3^18 / (2^22)"},
  };
  for (size_t i = 0; i < exp.size(); ++i) {
    const Result r = RunConstruction(secs[i]);
    EXPECT_EQ(r.l, exp[i].l) << "section " << i;
    EXPECT_EQ(r.s, 1) << "section " << i;
    EXPECT_EQ(r.det_l, exp[i].det_l) << "section " << i;
    EXPECT_TRUE(r.det_l_matches) << "section " << i << " (Thm-4 cross-check)";
    EXPECT_EQ(r.delta2.ToStringSqrt(), exp[i].delta_sqrt) << "section " << i;
    EXPECT_TRUE(r.delta2_matches) << "section " << i;
    EXPECT_EQ(r.min_dist2, Rat(6)) << "section " << i;
    EXPECT_TRUE(r.ok) << "section " << i;
  }
}

} // namespace
} // namespace antipode
