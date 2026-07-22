#include "antipode/base/prev_results.h"

#include <utility>
#include <vector>

namespace antipode {
namespace {

// (prime, exponent) pairs of delta^2 = (center density)^2 for one dimension.
// delta^2 has integer exponents: the "Center density" column of Cohn's table
// uses (half-)integer exponents of delta, and doubling clears the halves.
struct Row {
  int n = 0;
  std::vector<std::pair<long, long>> delta2; // prime and exponent
};

// Best-known center densities (as delta^2) from the "Center density" column of
// https://cohn.mit.edu/sphere-packing/, with every exponent doubled. The unit
// test cross-checks each value against the first two columns of
// sphere-packing-optimizer/prev_results.md.
const std::vector<Row> &Table() {
  static const std::vector<Row> table = {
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
      {38, {{2, 6}}},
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

} // namespace

std::optional<Factored> CenterDensitySqrPrevLowerBound(int n) {
  for (const Row &r : Table()) {
    if (r.n == n) {
      Factored f;
      for (const auto &[p, e] : r.delta2)
        f *= Factored::Prime(p, e);
      return f;
    }
  }
  // Deliberately no Z^n fallback: an untabulated dimension has no record to
  // compare against, and treating 2^-n as one would let a search "beat" a
  // number nobody holds. Callers must handle nullopt as a hard error.
  return std::nullopt;
}

} // namespace antipode
