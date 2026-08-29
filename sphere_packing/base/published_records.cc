#include "sphere_packing/base/published_records.h"

#include <utility>
#include <vector>

namespace antipode::base {
namespace {

// (prime, exponent) pairs of delta^2 = (center density)^2 for one dimension.
// delta^2 has integer exponents: the "Center density" column of Cohn's table
// uses (half-)integer exponents of delta, and doubling clears the halves.
struct CenterDensityRow {
  int n = 0;
  std::vector<std::pair<long, long>> delta2; // prime and exponent
};

// Best-known center densities (as delta^2) from the "Center density" column of
// https://cohn.mit.edu/sphere-packing/, with every exponent doubled. The unit
// test cross-checks each value against the first two columns of
// sphere-packing-optimizer/prev_results.md.
const std::vector<CenterDensityRow> &CenterDensityTable() {
  static const std::vector<CenterDensityRow> table = {
      {2, {{2, -2}, {3, -1}}},
      {3, {{2, -5}}},
      {4, {{2, -6}}},
      {5, {{2, -7}}},
      {6, {{2, -6}, {3, -1}}},
      {7, {{2, -8}}},
      {8, {{2, -8}}},
      {9, {{2, -9}}},
      {10, {{2, -14}, {5, 2}}},
      {11, {{2, -16}, {3, 4}}},
      {12, {{3, -6}}},
      {13, {{2, -16}, {3, 4}}},
      {14, {{2, -8}, {3, -1}}},
      {15, {{2, -9}}},
      {16, {{2, -8}}},
      {17, {{2, -8}}},
      {18, {{2, -36}, {3, 18}}},
      {19, {{3, -18}, {5, -21}, {13, 19}}},
      {20, {{2, -20}, {3, 40}, {5, -21}}},
      {21, {{2, -82}, {3, -23}, {43, 21}}},
      {22, {{2, -46}, {3, -21}, {11, 22}}},
      {23, {{2, -68}, {3, -24}, {23, 23}}},
      {24, {}},
      {25, {{2, -1}}},
      {26, {{3, -1}}},
      {27, {{2, -1}}},
      {28, {}},
      {29, {{2, -1}}},
      {30, {}},
      {31, {{2, -47}, {3, 30}}},
      {32, {{2, -48}, {3, 32}}},
      {33, {{2, -50}, {3, 33}}},
      {34, {{2, -50}, {3, 33}}},
      {35, {{2, 3}}},
      {36, {{2, 36}, {3, -20}}},
      {37, {{2, 5}}},
      // dim 38: SPLAG 3rd ed. p. xxxvii.
      // J. H. Conway and N. J. A. Sloane, Sphere packings,
      // lattices and groups, third edition, Grundlehren der
      // Mathematischen Wissenschaften 290, Springer-Verlag, New
      // York, 1999, doi:10.1007/978-1-4757-6568-7.
      {38, {{2, 6}}},
      // dim 39-43: CS82 Cor8.
      // J. H. Conway and N. J. A. Sloane, Laminated lattices, Ann.
      // of Math. (2) 116 (1982), 593–620, doi:10.2307/2007025.
      {39, {{2, -41}, {3, 32}, {7, -1}}},
      {40, {{2, -45}, {3, 34}}},
      {41, {{2, -43}, {3, 34}}},
      {42, {{2, -44}, {3, 36}}},
      {43, {{2, -45}, {3, 38}}},
      {44, {{2, -44}, {5, -43}, {11, -46}, {157, 44}}},
      {45, {{2, -183}, {23, 45}}},
      {46, {{3, -93}, {13, 46}}},
      {47, {{2, -236}, {47, 47}}},
      {48, {{2, -48}, {3, 48}}},
  };
  return table;
}

// Best-known kissing number lower bounds: the "Lower bound" column of
// https://cohn.mit.edu/kissing-numbers/ , except dims 42-47, where the
// certified Conway-Sloane 1982 Cor. 8 bare sections of P48p exceed that
// column (cs82_cor8_main, certificates in packings_out/reproductions/
// cs82cor8/, each recounted by verify_main --kissing). long is 64-bit
// on every supported platform (LP64), so the dim-72 value fits.
const std::vector<std::pair<int, long>> &KissingTable() {
  // clang-format off
  static const std::vector<std::pair<int, long>> table = {
      {1, 2},           {2, 6},        {3, 12},       {4, 24},
      {5, 40},          {6, 72},       {7, 126},      {8, 240},
      {9, 306},         {10, 510},     {11, 604},     {12, 841},
      {13, 1154},       {14, 1932},    {15, 2564},    {16, 4320},
      {17, 5730},       {18, 7654},    {19, 11948},   {20, 19448},
      {21, 29768},      {22, 49896},   {23, 93150},   {24, 196560},
      {25, 197056},     {26, 198550},  {27, 200044},  {28, 204520},
      {29, 209496},     {30, 220440},  {31, 238350},  {32, 345408},
      {33, 360640},     {34, 380868},  {35, 409548},  {36, 484568},
      {37, 494312},     {38, 566652},  {39, 755988},  {40, 1064368},
      {41, 1170384},
      {42, 1541292},  // P48p-cor8-dim42 (perp sqrt(3)D6); Cohn column: 1250676
      {43, 2545056},  // P48p-cor8-dim43 (perp sqrt(3)D5); Cohn column: 1745692
      {44, 4153600},  // P48p-cor8-dim44 (perp sqrt(3)D4); Cohn column: 2948552
      {45, 6702080},  // P48p-cor8-dim45 (perp sqrt(3)D3); Cohn column: 3047160
      {46, 12309600}, // P48p-cor8-dim46 (perp sqrt(3)A2); Cohn column: 5318060
      {47, 23766960}, // P48p-cor8-dim47 (perp sqrt(3)A1); Cohn column: 9741412
      {48, 52416000},
      {72, 6218175600},
  };
  // clang-format on
  return table;
}

} // namespace

std::optional<Factored> RecordDelta2(int n) {
  for (const CenterDensityRow &r : CenterDensityTable()) {
    if (r.n == n) {
      Factored f;
      for (const auto &[p, e] : r.delta2)
        f *= Factored::PrimePower(p, e);
      return f;
    }
  }
  // Deliberately no Z^n fallback: an untabulated dimension has no record to
  // compare against, and treating 2^-n as one would let a search "beat" a
  // number nobody holds. Callers must handle nullopt as a hard error.
  return std::nullopt;
}

std::optional<long> RecordKissing(int n) {
  for (const auto &[dim, k] : KissingTable())
    if (dim == n)
      return k;
  // Same convention as RecordDelta2: no fallback, callers
  // must treat an untabulated dimension as a hard error.
  return std::nullopt;
}

} // namespace antipode::base
