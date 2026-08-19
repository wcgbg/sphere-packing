// M9a: the Cor. 8 complement chain and the Hermite-floor targets, validated
// without building any ambient. Determinants, minimal norms, and the exact
// delta^2 identity delta^2(dim 48-k) = (3/2)^(48-k) / det(complement) against
// the Conway-Sloane 1982 record values (hardcoded literals, not prev_results
// relations, so adopting a new record into the table cannot rot this test).
#include "sphere_packing/base/exact.h"
#include "sphere_packing/base/published_records.h"
#include "sphere_packing/core/cs82_cor8.h"
#include "sphere_packing/linalg/lattice_ops.h"
#include "sphere_packing/linalg/linalg.h"

#include "gtest/gtest.h"

namespace antipode::core {
namespace {

TEST(Cs82Cor8Targets, ComplementDeterminants) {
  EXPECT_EQ(linalg::Det(Cs82Cor8AnGram(1)), Int(6));     // sqrt(3) A1 = 2*3
  EXPECT_EQ(linalg::Det(Cs82Cor8AnGram(2)), Int(27));    // sqrt(3) A2 = 3*3^2
  EXPECT_EQ(linalg::Det(Cs82Cor8AnGram(3)), Int(108));   // sqrt(3) A3 = 4*3^3
  EXPECT_EQ(linalg::Det(Cs82Cor8DnGram(3)), Int(108));   // D3 = A3, fork basis
  EXPECT_EQ(linalg::Det(Cs82Cor8DnGram(4)), Int(324));   // sqrt(3) D4 = 4*3^4
  EXPECT_EQ(linalg::Det(Cs82Cor8DnGram(5)), Int(972));   // sqrt(3) D5 = 4*3^5
  EXPECT_EQ(linalg::Det(Cs82Cor8DnGram(6)), Int(2916));  // sqrt(3) D6 = 4*3^6
  EXPECT_EQ(linalg::Det(Cs82Cor8DnGram(7)), Int(8748));  // sqrt(3) D7 = 4*3^7
  EXPECT_EQ(linalg::Det(Cs82Cor8SnGram(7)), Int(8748));  // S7, same det as D7
  EXPECT_EQ(linalg::Det(Cs82Cor8SnGram(8)), Int(23328)); // S8 = 32*3^6
  EXPECT_EQ(linalg::Det(Cs82Cor8SnGram(9)), Int(61236)); // S9 = 2^2*3^7*7
  EXPECT_EQ(linalg::Det(Cs82Cor8SnGram(10)), Int(157464)); // S10 = 2^3*3^9
}

// The closed-form ls71-frame bases realize exactly the complement Grams:
// Gram(basis) == 12 * gram (P48p ambient units are 1/(2 sqrt 3)).
TEST(Cs82Cor8Targets, BasesMatchGrams) {
  auto scaled = [](const IntMat &g) {
    IntMat s(g.Rows(), g.Cols());
    fmpz_mat_scalar_mul_si(s.raw(), g.raw(), 12); // s = 12 * g
    return s;
  };
  for (int k = 1; k <= 14; ++k)
    EXPECT_EQ(linalg::Gram(Cs82Cor8AnBasis(k)), scaled(Cs82Cor8AnGram(k)))
        << "A" << k;
  for (int k = 2; k <= 15; ++k)
    EXPECT_EQ(linalg::Gram(Cs82Cor8DnBasis(k)), scaled(Cs82Cor8DnGram(k)))
        << "D" << k;
  for (int k = 3; k <= 13; ++k)
    EXPECT_EQ(linalg::Gram(Cs82Cor8SnBasis(k)), scaled(Cs82Cor8SnGram(k)))
        << "S" << k;
}

TEST(Cs82Cor8Targets, FloorDeterminants) {
  EXPECT_EQ(linalg::Det(FloorTargetGram(6)), Int(2187)); // sqrt(3) E6 = 3^7
  EXPECT_EQ(linalg::Det(FloorTargetGram(7)), Int(4374)); // sqrt(3) E7 = 2*3^7
  EXPECT_EQ(linalg::Det(FloorTargetGram(8)), Int(6561)); // sqrt(3) E8 = 3^8
}

// Every target is an even lattice with minimal norm exactly 6: the diagonal is
// even, no nonzero vector has norm <= 4 (even, so this is min > 4), and the
// basis itself provides norm-6 vectors.
TEST(Cs82Cor8Targets, MinNormExactlySix) {
  std::vector<IntMat> targets = {
      Cs82Cor8AnGram(1),  Cs82Cor8AnGram(2),  Cs82Cor8AnGram(3),
      Cs82Cor8DnGram(3),  Cs82Cor8DnGram(4),  Cs82Cor8DnGram(5),
      Cs82Cor8DnGram(6),  Cs82Cor8DnGram(7),  Cs82Cor8SnGram(7),
      Cs82Cor8SnGram(8),  Cs82Cor8SnGram(9),  Cs82Cor8SnGram(10),
      FloorTargetGram(6), FloorTargetGram(7), FloorTargetGram(8),
  };
  for (const IntMat &g : targets) {
    bool has_norm6_diag = false;
    for (long i = 0; i < g.Rows(); ++i) {
      EXPECT_EQ(g(i, i) % Int(2), Int(0)) << "odd diagonal entry";
      if (g(i, i) == Int(6))
        has_norm6_diag = true;
    }
    EXPECT_TRUE(has_norm6_diag);
    EXPECT_TRUE(linalg::EnumerateGramVectors(g, Int(4)).empty())
        << "target has a vector of norm <= 4";
  }
}

// delta^2(dim 48-k) = (3/2)^(48-k) / det(complement), by Thm 4 (det E = det F)
// and min(E) >= min(P48p) = 6. The right-hand sides are the Cor. 8 record
// values, matching prev_results today; assert the identity against hardcoded
// literals and only >= against the live table (records can only improve).
TEST(Cs82Cor8Targets, ThresholdsMatchCs82Cor8Delta2) {
  struct Row {
    IntMat g;
    long det = 0;
    Factored lit;
  };
  // lit = 3^e3 / (2^e2 * 7^e7): the Cor. 8 record delta^2 for dim 48-k.
  auto lit = [](long e3, long e2, long e7) {
    Factored f = Factored::PrimePower(3, e3);
    f /= Factored::PrimePower(2, e2);
    if (e7 != 0)
      f /= Factored::PrimePower(7, e7);
    return f;
  };
  const std::vector<Row> rows = {
      {Cs82Cor8AnGram(1), 6, lit(46, 48, 0)},       // dim 47
      {Cs82Cor8AnGram(2), 27, lit(43, 46, 0)},      // dim 46
      {Cs82Cor8AnGram(3), 108, lit(42, 47, 0)},     // dim 45
      {Cs82Cor8DnGram(4), 324, lit(40, 46, 0)},     // dim 44
      {Cs82Cor8DnGram(5), 972, lit(38, 45, 0)},     // dim 43
      {Cs82Cor8DnGram(6), 2916, lit(36, 44, 0)},    // dim 42
      {Cs82Cor8DnGram(7), 8748, lit(34, 43, 0)},    // dim 41 (D7)
      {Cs82Cor8SnGram(7), 8748, lit(34, 43, 0)},    // dim 41 (S7)
      {Cs82Cor8SnGram(8), 23328, lit(34, 45, 0)},   // dim 40
      {Cs82Cor8SnGram(9), 61236, lit(32, 41, 1)},   // dim 39
      {Cs82Cor8SnGram(10), 157464, lit(29, 41, 0)}, // dim 38
  };
  for (const Row &r : rows) {
    EXPECT_EQ(linalg::Det(r.g), Int(r.det));
    const int l = 48 - static_cast<int>(r.g.Rows());
    Factored delta2 = Factored::FromRat(RPow(Rat(3, 2), l) / Rat(r.det));
    EXPECT_EQ(delta2, r.lit) << "dim " << l;
    auto prev = base::RecordDelta2(l);
    ASSERT_TRUE(prev.has_value()) << "dim " << l;
    EXPECT_GE(prev->ToRat(), r.lit.ToRat()) << "dim " << l;
  }
}

} // namespace
} // namespace antipode::core
