// Verifies the new density-record packings of arXiv:2505.02394
// (Chen-Hu-Li-Wang-Wu): suboptimal sections of the Leech lattice (dims 19-23)
// and of P48p (dims 44-47). Each is checked against the paper's exact det L and
// center density.
#include "sphere_packing/base/exact.h"
#include "sphere_packing/core/chlww25_sections.h"
#include "sphere_packing/core/packing.h"
#include "sphere_packing/lattices/p48pq.h"
#include "sphere_packing/lattices/ternary_codes.h"

#include "gtest/gtest.h"

#include <string>

namespace antipode::core {
namespace {

struct Expect {
  std::string name;
  int l = 0;
  Rat det_l;
  std::string delta_sqrt;
  Rat min_dist2;
  double delta = 0.0;
};

void CheckSection(const PackingSpec &c, const Expect &e) {
  Packing r = BuildPacking(c);
  EXPECT_EQ(r.name, e.name);
  EXPECT_EQ(r.l, e.l) << e.name;
  EXPECT_EQ(r.det_l, e.det_l) << e.name;
  EXPECT_TRUE(r.det_l_matches) << e.name;
  EXPECT_TRUE(r.delta2_matches) << e.name << " delta^2 mismatch";
  EXPECT_EQ(r.delta2.ToStringSqrt(), e.delta_sqrt) << e.name;
  EXPECT_EQ(r.min_dist2, e.min_dist2) << e.name;
  EXPECT_NEAR(r.delta, e.delta, e.delta * 1e-4) << e.name;
  EXPECT_TRUE(r.all_match) << e.name;
}

// Leech sections, returned in the order {23, 21, 20, 19}.
TEST(Chlww25Sections, LeechDims19to23) {
  std::vector<PackingSpec> secs = MakeChlww25LeechSections();
  ASSERT_EQ(secs.size(), 4u);
  const Expect exp[4] = {
      {"A23", 23, Rat(6), "23^11.5 / (2^34 * 3^12)", Rat(23, 6), 0.500490},
      {"A21", 21, Rat(36), "43^10.5 / (2^41 * 3^11.5)", Rat(43, 12), 0.210036},
      {"A20", 20, Rat(125), "3^20 / (2^10 * 5^10.5)", Rat(18, 5), 0.155934},
      {"A19", 19, Rat(300), "13^9.5 / (3^9 * 5^10.5)", Rat(52, 15), 0.088958},
  };
  for (int i = 0; i < 4; ++i)
    CheckSection(secs[i], exp[i]);
}

// P48p sections, returned in the order {47, 45, 44}.
TEST(Chlww25Sections, P48pDims44to47) {
  lattices::P48Lattice p48 =
      lattices::BuildP48(lattices::PlessSymmetryCode(), "P48p");
  std::vector<PackingSpec> secs = MakeChlww25P48Sections(p48);
  ASSERT_EQ(secs.size(), 3u);
  const Expect exp[3] = {
      {"A47", 47, Rat(8), "47^23.5 / (2^118)", Rat(47, 8), 5925.979887},
      {"A45", 45, Rat(128), "23^22.5 / (2^91.5)", Rat(23, 4), 1243.459679},
      {"A44", 44, Rat(605), "157^22 / (2^22 * 5^21.5 * 11^23)", Rat(314, 55),
       509.618983},
  };
  for (int i = 0; i < 3; ++i)
    CheckSection(secs[i], exp[i]);
}

} // namespace
} // namespace antipode::core
