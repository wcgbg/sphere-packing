#include "sphere_packing/base/exact.h"
#include "sphere_packing/core/cs96_sections.h"
#include "sphere_packing/core/packing.h"
#include "sphere_packing/lattices/p48pq.h"
#include "sphere_packing/lattices/ternary_codes.h"

#include "gtest/gtest.h"

namespace antipode::core {
namespace {

// All four P48p sections (dims 47, 46, 45, 44): exact det L and center density.
TEST(Cs96Sections, P48pDims44to47) {
  lattices::P48Lattice p48 =
      lattices::BuildP48(lattices::PlessSymmetryCode(), "P48p");
  std::vector<PackingSpec> secs = MakeCs96P48Sections(p48);
  ASSERT_EQ(secs.size(), 4u);

  struct Expect {
    int l = 0;
    Rat det_l;
    std::string delta_sqrt;
  };
  const Expect exp[4] = {
      {47, Rat(6), "5^23.5 * 7^23.5 / (2^70 * 3^24)"},
      {46, Rat(27), "13^23 / (3^46.5)"},
      {45, Rat(108), "17^22.5 / (2^44 * 3^24)"},
      {44, Rat(324), "17^22 / (2^43 * 3^24)"},
  };

  for (int i = 0; i < 4; ++i) {
    Packing r = BuildPacking(secs[i]);
    EXPECT_EQ(r.l, exp[i].l) << "section " << i;
    EXPECT_EQ(r.det_l, exp[i].det_l) << "section " << i;
    EXPECT_TRUE(r.det_l_matches) << "section " << i;
    EXPECT_TRUE(r.delta2_matches) << "section " << i << " delta^2 mismatch";
    EXPECT_EQ(r.delta2.ToStringSqrt(), exp[i].delta_sqrt) << "section " << i;
    EXPECT_EQ(r.min_dist2, Rat(6) - secs[i].beta);
    EXPECT_TRUE(r.all_match) << "section " << i;
  }
}

} // namespace
} // namespace antipode::core
