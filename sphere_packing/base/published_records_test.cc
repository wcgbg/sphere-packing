#include "sphere_packing/base/published_records.h"

#include "gtest/gtest.h"

#include <cmath>
#include <utility>

#include "sphere_packing/base/exact.h"

namespace antipode::base {
namespace {

// (n, center-density lower bound): the "Center density" column of
// https://cohn.mit.edu/sphere-packing/, i.e. the best packings documented
// BEFORE this project. The packings this repository certifies in dimensions
// 38-43 all exceed these values; that is what makes them records, and
// ExactRepresentation below asserts it.
struct ExpectedDelta2 {
  int n = 0;
  double center_density = 0.0; // delta = sqrt(delta^2)
};
const ExpectedDelta2 kExpectedDelta2[] = {
    {2, 0.288675134594813},
    {3, 0.176776695296637},
    {4, 0.125},
    {5, 0.0883883476483184},
    {6, 0.0721687836487032},
    {7, 0.0625},
    {8, 0.0625},
    {9, 0.0441941738241592},
    {10, 0.0390625},
    {11, 0.03515625},
    {12, 0.037037037037037},
    {13, 0.03515625},
    {14, 0.0360843918243516},
    {15, 0.0441941738241592},
    {16, 0.0625},
    {17, 0.0625},
    {18, 0.0750846862792969},
    {19, 0.0889581021292277},
    {20, 0.155933738870438},
    {21, 0.210036383636739},
    {22, 0.332549624597782},
    {23, 0.50048977006304},
    {24, 1},
    {25, 0.707106781186548},
    {26, 0.577350269189626},
    {27, 0.707106781186548},
    {28, 1},
    {29, 0.707106781186548},
    {30, 1},
    {31, 1.20952241925181},
    {32, 2.56578451395035},
    {33, 2.22203456971771},
    {34, 2.22203456971771},
    {35, 2.82842712474619},
    {36, 4.43943165845315},
    {37, 5.65685424949238},
    {38, 8},                // lattice D_38, SPLAG 3rd ed. p. xxxvii
    {39, 10.9717560908486}, // Conway-Sloane 1982, Cor. 8 (S_9)
    {40, 21.7714035465327}, // Conway-Sloane 1982, Cor. 8 (S_8)
    {41, 43.5428070930653}, // Conway-Sloane 1982, Cor. 8 (D_7 / S_7)
    {42, 92.3682425022125}, // Conway-Sloane 1982, Cor. 8 (D_6)
    {43, 195.942631918794}, // Conway-Sloane 1982, Cor. 8 (D_5)
    {44, 509.618982642864},
    {45, 1243.45967883247},
    {46, 2719.93645952449},
    {47, 5925.97988706758},
    {48, 16834.1121960282},
};

// The returned Factored is delta^2, so its square root is the center density
// and must match the table above.
TEST(PublishedRecords, Delta2MatchesPublishedTable) {
  for (const ExpectedDelta2 &e : kExpectedDelta2) {
    auto r = RecordDelta2(e.n);
    ASSERT_TRUE(r.has_value()) << "n = " << e.n;
    double delta = std::sqrt(r->ToDouble());
    EXPECT_NEAR(delta, e.center_density, 1e-9 * e.center_density)
        << "n = " << e.n;
  }
}

// A few exact (not just numeric) checks of the fully-factored delta^2.
TEST(PublishedRecords, Delta2ExactRepresentation) {
  // n=2 (hexagonal A2): delta = 1/(2*sqrt(3)), delta^2 = 1/12.
  auto a2 = RecordDelta2(2);
  ASSERT_TRUE(a2.has_value());
  EXPECT_EQ(a2->ToRat(), Rat(1, 12));
  EXPECT_EQ(a2->ToStringSqrt(), "1 / (2 * 3^0.5)");

  // n=8 (E8): delta = 1/16, delta^2 = 1/256.
  EXPECT_EQ(RecordDelta2(8)->ToRat(), Rat(1, 256));

  // n=24 (Leech): delta = 1, delta^2 = 1.
  EXPECT_EQ(RecordDelta2(24)->ToRat(), Rat(1));

  // n=44 record (arXiv:2505.02394): delta = 157^22 / (2^22 * 5^21.5 * 11^23).
  EXPECT_EQ(RecordDelta2(44)->ToStringSqrt(),
            "157^22 / (2^22 * 5^21.5 * 11^23)");

  // Dimensions 38-43 hold the records this project set out to beat: the
  // lattice D_38 and the Conway-Sloane 1982 Cor. 8 cross-sections of P48p.
  EXPECT_EQ(RecordDelta2(38)->ToStringSqrt(), "2^3");
  EXPECT_EQ(RecordDelta2(39)->ToStringSqrt(), "3^16 / (2^20.5 * 7^0.5)");
  EXPECT_EQ(RecordDelta2(40)->ToStringSqrt(), "3^17 / (2^22.5)");
  EXPECT_EQ(RecordDelta2(41)->ToStringSqrt(), "3^17 / (2^21.5)");
  EXPECT_EQ(RecordDelta2(42)->ToStringSqrt(), "3^18 / (2^22)");
  EXPECT_EQ(RecordDelta2(43)->ToStringSqrt(), "3^19 / (2^22.5)");

  // Every packing this repository certifies in dimensions 38-43 strictly
  // exceeds the tabulated value -- the claim of the paper, pinned here from
  // the certificates (records/dim38-delta9, dim39-delta18, dim40-delta41,
  // dim41-delta61, dim42-delta106 and dim43-delta226). Adopting any of them
  // into the table above
  // would turn the corresponding EXPECT_GT into an equality.
  auto frac = [](std::initializer_list<std::pair<long, long>> pe) {
    Factored f;
    for (const auto &[p, e] : pe)
      f *= Factored::PrimePower(p, e);
    return f.ToRat();
  };
  EXPECT_GT(frac({{3, 31}, {2, -38}, {5, -2}}), RecordDelta2(38)->ToRat());
  EXPECT_GT(frac({{3, 32}, {2, -40}, {5, -1}}), RecordDelta2(39)->ToRat());
  EXPECT_GT(frac({{3, 32}, {2, -40}}), RecordDelta2(40)->ToRat());
  EXPECT_GT(frac({{3, 34}, {2, -42}}), RecordDelta2(41)->ToRat());
  EXPECT_GT(frac({{3, 35}, {2, -42}}), RecordDelta2(42)->ToRat());
  EXPECT_GT(frac({{137, 43}, {2, -223}, {3, -42}}), RecordDelta2(43)->ToRat());
}

// Dimensions with no documented delta^2 record return nullopt -- there is
// deliberately NO Z^n fallback (an untabulated dimension has no delta^2 record
// to "beat"; treating 2^-n as one would produce false records).
TEST(PublishedRecords, Delta2UntabulatedDimensionsHaveNoRecord) {
  EXPECT_FALSE(RecordDelta2(1).has_value());
  EXPECT_FALSE(RecordDelta2(50).has_value());
  // 69-71: no documented record anywhere as of 2026-07 (Cohn's table and the
  // Nebe--Sloane catalogue skip 49-71 except 56/64); plan M5's certified
  // Gamma72 sections will fill these.
  EXPECT_FALSE(RecordDelta2(69).has_value());
  EXPECT_FALSE(RecordDelta2(70).has_value());
  EXPECT_FALSE(RecordDelta2(71).has_value());
}

// Spot checks of the kissing table against independently famous values
// (dims 1-4, 8, 24 are proven optimal; 48 and 72 are the P48/Gamma72
// minimal-vector counts) and the records this project competes with.
TEST(PublishedRecords, KissingNumberSpotChecks) {
  EXPECT_EQ(RecordKissing(1), 2);
  EXPECT_EQ(RecordKissing(2), 6);
  EXPECT_EQ(RecordKissing(3), 12);
  EXPECT_EQ(RecordKissing(4), 24);
  EXPECT_EQ(RecordKissing(8), 240);     // E8
  EXPECT_EQ(RecordKissing(24), 196560); // Leech
  EXPECT_EQ(RecordKissing(39), 755988);
  EXPECT_EQ(RecordKissing(40), 1064368);
  EXPECT_EQ(RecordKissing(41), 1170384);
  // The certified Cor. 8 bare section P48p-cor8-dim42 (perp sqrt(3)D6);
  // Cohn's column has 1250676.
  EXPECT_EQ(RecordKissing(42), 1541292);
  // The certified Cor. 8 bare section P48p-cor8-dim43 (perp sqrt(3)D5),
  // adopted 2026-08-10; Cohn's column has 1745692.
  EXPECT_EQ(RecordKissing(43), 2545056);
  // The certified Cor. 8 bare section P48p-cor8-dim45 (perp sqrt(3)D3);
  // Cohn's column has 3047160.
  EXPECT_EQ(RecordKissing(45), 6702080);
  EXPECT_EQ(RecordKissing(48), 52416000); // P48 minimal shell
  EXPECT_EQ(RecordKissing(72), 6218175600L);
}

// Untabulated dimensions return nullopt, same hard-error convention as the
// center-density table (49-71 except 72 are absent from Cohn's page).
TEST(PublishedRecords, KissingNumberUntabulatedDimensions) {
  EXPECT_FALSE(RecordKissing(0).has_value());
  EXPECT_FALSE(RecordKissing(49).has_value());
  EXPECT_FALSE(RecordKissing(56).has_value());
  EXPECT_FALSE(RecordKissing(71).has_value());
  EXPECT_FALSE(RecordKissing(73).has_value());
}

} // namespace
} // namespace antipode::base
