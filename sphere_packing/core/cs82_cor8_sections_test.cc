// The Cor. 8 chain in P48p, fast half: the k = 1..6 complements (packing
// dims 47..42, with both dimension-45 embeddings) as bare sections
// (s = 1). Verifies exact det L, exact delta^2 against hardcoded strings
// (never a "ties the delta^2 record" relation, which would rot when a new
// record is adopted), the minimal distance mu = 6, and -- via det_l_matches,
// since expected_det_l is det K -- the Thm-4 cross-check det L == det K. The
// deeper k = 7..10 complements (multi-minute) live in cs82_cor8_slow_test
// (manual).
#include "sphere_packing/base/exact.h"
#include "sphere_packing/core/cs82_cor8.h"
#include "sphere_packing/core/packing.h"
#include "sphere_packing/lattices/p48pq.h"
#include "sphere_packing/lattices/ternary_codes.h"

#include "gtest/gtest.h"

namespace antipode::core {
namespace {

TEST(Cs82Cor8Sections, P48pDims47To42) {
  lattices::P48Lattice p48 =
      lattices::BuildP48(lattices::PlessSymmetryCode(), "P48p");
  std::vector<PackingSpec> secs = MakeCs82Cor8Sections(p48);
  ASSERT_GE(secs.size(), 7u);

  struct Expected {
    int l = 0;
    Rat det_l;
    std::string delta_sqrt;
  };
  // In MakeCs82Cor8Sections order: sqrt(3)A1, A2, A3, then the D-fork
  // sqrt(3)D3 (the second dimension-45 embedding of the same lattice), then
  // sqrt(3)D4..D6.
  const std::vector<Expected> exp = {
      {47, Rat(6), "3^23 / (2^24)"},     {46, Rat(27), "3^21.5 / (2^23)"},
      {45, Rat(108), "3^21 / (2^23.5)"}, {45, Rat(108), "3^21 / (2^23.5)"},
      {44, Rat(324), "3^20 / (2^23)"},   {43, Rat(972), "3^19 / (2^22.5)"},
      {42, Rat(2916), "3^18 / (2^22)"},
  };
  for (size_t i = 0; i < exp.size(); ++i) {
    const Packing r = BuildPacking(secs[i]);
    EXPECT_EQ(r.l, exp[i].l) << "section " << i;
    EXPECT_EQ(r.s, 1) << "section " << i;
    EXPECT_EQ(r.det_l, exp[i].det_l) << "section " << i;
    EXPECT_TRUE(r.det_l_matches) << "section " << i << " (Thm-4 cross-check)";
    EXPECT_EQ(r.delta2.ToStringSqrt(), exp[i].delta_sqrt) << "section " << i;
    EXPECT_TRUE(r.delta2_matches) << "section " << i;
    EXPECT_EQ(r.min_dist2, Rat(6)) << "section " << i;
    EXPECT_TRUE(r.all_match) << "section " << i;
  }
}

} // namespace
} // namespace antipode::core
