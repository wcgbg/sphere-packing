// M9a: the Cor. 8 complement chain and the Hermite-floor targets, validated
// without building any ambient. Determinants, minimal norms, and the exact
// delta^2 identity delta^2(dim 48-k) = (3/2)^(48-k) / det(complement) against
// the Conway-Sloane 1982 record values (hardcoded literals, not prev_results
// relations, so adopting a new record into the table cannot rot this test).
#include "antipode/base/exact.h"
#include "antipode/base/prev_results.h"
#include "antipode/core/constructions.h"
#include "antipode/linalg/lattice_ops.h"
#include "antipode/linalg/linalg.h"

#include "gtest/gtest.h"

namespace antipode {
namespace {

TEST(Cor8Targets, ComplementDeterminants) {
  EXPECT_EQ(Det(Cor8ComplementGram(5)), Int(972));   // sqrt(3) D5 = 4*3^5
  EXPECT_EQ(Det(Cor8ComplementGram(6)), Int(2916));  // sqrt(3) D6 = 4*3^6
  EXPECT_EQ(Det(Cor8ComplementGram(7)), Int(8748));  // sqrt(3) D7 = 4*3^7
  EXPECT_EQ(Det(Cor8S7Gram()), Int(8748));           // S7, same det as D7
  EXPECT_EQ(Det(Cor8ComplementGram(8)), Int(23328)); // S8 = 32*3^6
  EXPECT_EQ(Det(Cor8ComplementGram(9)), Int(61236)); // S9 = 2^2*3^7*7
}

TEST(Cor8Targets, FloorDeterminants) {
  EXPECT_EQ(Det(FloorTargetGram(6)), Int(2187)); // sqrt(3) E6 = 3^7
  EXPECT_EQ(Det(FloorTargetGram(7)), Int(4374)); // sqrt(3) E7 = 2*3^7
  EXPECT_EQ(Det(FloorTargetGram(8)), Int(6561)); // sqrt(3) E8 = 3^8
}

// Every target is an even lattice with minimal norm exactly 6: the diagonal is
// even, no nonzero vector has norm <= 4 (even, so this is min > 4), and the
// basis itself provides norm-6 vectors.
TEST(Cor8Targets, MinNormExactlySix) {
  std::vector<IntMat> targets = {
      Cor8ComplementGram(5), Cor8ComplementGram(6), Cor8ComplementGram(7),
      Cor8S7Gram(),          Cor8ComplementGram(8), Cor8ComplementGram(9),
      FloorTargetGram(6),    FloorTargetGram(7),    FloorTargetGram(8),
  };
  for (const IntMat &g : targets) {
    bool has_norm6_diag = false;
    for (long i = 0; i < g.Rows(); ++i) {
      EXPECT_EQ(g(i, i) % Int(2), Int(0)) << "odd diagonal entry";
      if (g(i, i) == Int(6))
        has_norm6_diag = true;
    }
    EXPECT_TRUE(has_norm6_diag);
    EXPECT_TRUE(EnumerateGramVectors(g, Int(4)).empty())
        << "target has a vector of norm <= 4";
  }
}

// delta^2(dim 48-k) = (3/2)^(48-k) / det(complement), by Thm 4 (det E = det F)
// and min(E) >= min(P48p) = 6. The right-hand sides are the Cor. 8 record
// values, matching prev_results today; assert the identity against hardcoded
// literals and only >= against the live table (records can only improve).
TEST(Cor8Targets, ThresholdsMatchCor8Delta2) {
  struct Row {
    int k = 0;
    long det = 0;
    Factored lit;
  };
  // lit = 3^e3 / (2^e2 * 7^e7): the Cor. 8 record delta^2 for dim 48-k.
  auto lit = [](long e3, long e2, long e7) {
    Factored f = Factored::Prime(3, e3);
    f /= Factored::Prime(2, e2);
    if (e7 != 0)
      f /= Factored::Prime(7, e7);
    return f;
  };
  const std::vector<Row> rows = {
      {5, 972, lit(38, 45, 0)},   // dim 43
      {6, 2916, lit(36, 44, 0)},  // dim 42
      {7, 8748, lit(34, 43, 0)},  // dim 41
      {8, 23328, lit(34, 45, 0)}, // dim 40
      {9, 61236, lit(32, 41, 1)}, // dim 39
  };
  for (const Row &r : rows) {
    EXPECT_EQ(Det(Cor8ComplementGram(r.k)), Int(r.det));
    const int l = 48 - r.k;
    Factored delta2 = Factored::FromRat(RPow(Rat(3, 2), l) / Rat(r.det));
    EXPECT_EQ(delta2, r.lit) << "dim " << l;
    auto prev = CenterDensitySqrPrevLowerBound(l);
    ASSERT_TRUE(prev.has_value()) << "dim " << l;
    EXPECT_GE(prev->ToRat(), r.lit.ToRat()) << "dim " << l;
  }
}

} // namespace
} // namespace antipode
