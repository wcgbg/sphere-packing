// The chain's section Grams and density identities, validated without
// building any ambient: determinants, minimal norms, the exact delta^2 values
// (hardcoded literals; the live table is only compared by >, pinning that
// every one of them beats the tabulated record), and the legacy
// dimension-39 cluster point a/6 of norm 1/6.
#include "sphere_packing/base/exact.h"
#include "sphere_packing/base/published_records.h"
#include "sphere_packing/core/chain_sections.h"
#include "sphere_packing/linalg/lattice_ops.h"
#include "sphere_packing/linalg/linalg.h"

#include "gtest/gtest.h"

namespace antipode::core {
namespace {

TEST(ChainTargets, Determinants) {
  EXPECT_EQ(linalg::Det(ChainGram(6)), Int(2187)); // sqrt(3)E6 = 3^7
  EXPECT_EQ(linalg::Det(ChainGram(7)), Int(4374)); // sqrt(3)E7 = 2*3^7
  EXPECT_EQ(linalg::Det(ChainGram(8)), Int(6561)); // sqrt(3)E8 = 3^8
}

// Theorem 4: the chain's determinants, including the two that only the
// extension search produces. A chain assembled by search must match these.
TEST(ChainTargets, ChainDetTable) {
  EXPECT_EQ(ChainDet(6), Int(2187));
  EXPECT_EQ(ChainDet(7), Int(4374));
  EXPECT_EQ(ChainDet(8), Int(6561));
  EXPECT_EQ(ChainDet(9), Int(21870));
  EXPECT_EQ(ChainDet(10), Int(54675));
  for (int k = 6; k <= 8; ++k)
    EXPECT_EQ(ChainDet(k), linalg::Det(ChainGram(k))) << "k=" << k;
}

// ChainRank maps both spellings of the closed-form sections, and maps the
// legacy name to 9 as well -- callers must dispatch on the name, not the rank.
TEST(ChainTargets, RankNames) {
  EXPECT_EQ(ChainRank("E6"), 6);
  EXPECT_EQ(ChainRank("K6"), 6);
  EXPECT_EQ(ChainRank("E8"), 8);
  EXPECT_EQ(ChainRank("K10"), 10);
  EXPECT_EQ(ChainRank("K9"), 9);
  EXPECT_EQ(ChainRank("E8A1"), 0);
  EXPECT_EQ(ChainRank("D5"), 0);
  EXPECT_EQ(ChainRank(""), 0);
}

// Bourbaki order: E6 and E7 are the leading blocks of E8, which is what makes
// K6 < K7 < K8 a row-prefix relation rather than a separate proof.
TEST(ChainTargets, NestedLeadingBlocks) {
  const IntMat g8 = ChainGram(8);
  for (int k = 6; k <= 8; ++k) {
    const IntMat g = ChainGram(k);
    EXPECT_EQ(g, FloorTargetGram(k));
    for (long i = 0; i < k; ++i)
      for (long j = 0; j < k; ++j)
        EXPECT_EQ(g(i, j), g8(i, j)) << "k=" << k;
  }
}

TEST(ChainTargets, MinNormExactlySix) {
  for (int k = 6; k <= 8; ++k) {
    const IntMat g = ChainGram(k);
    for (long i = 0; i < k; ++i)
      EXPECT_EQ(g(i, i), Int(6));
    EXPECT_TRUE(linalg::EnumerateGramVectorsFloat(g, Int(4)).empty())
        << "k=" << k << ": a vector of norm <= 4";
  }
}

// delta^2 = s^2 ((6 - beta)/4)^(48-k) / det, against the literals the
// sections carry, and strictly above both the records they beat (Cor. 8 in
// dims 40-42, hardcoded so a change to the table cannot rot this test) and
// the live table.
TEST(ChainTargets, Delta2LiteralsBeatRecords) {
  auto lit = [](long e3, long e2) { // 3^e3 / 2^e2
    Factored f = Factored::PrimePower(3, e3);
    f /= Factored::PrimePower(2, e2);
    return f;
  };
  struct Row {
    int k;
    long s;
    Rat beta;
    Factored lit;
    Factored replaced; // the Cor. 8 record this beats
  };
  const std::vector<Row> rows = {
      {6, 1, Rat(0), lit(35, 42), lit(36, 44)},
      {7, 1, Rat(0), lit(34, 42), lit(34, 43)},
      {8, 1, Rat(0), lit(32, 40), lit(34, 45)},
  };
  for (const Row &r : rows) {
    const int l = 48 - r.k;
    const Rat det = Rat(linalg::Det(ChainGram(r.k)));
    const Rat delta2 =
        Rat(r.s * r.s) * RPow((Rat(6) - r.beta) / Rat(4), l) / det;
    EXPECT_EQ(Factored::FromRat(delta2), r.lit) << "dim " << l;
    EXPECT_GT(r.lit.ToRat(), r.replaced.ToRat()) << "dim " << l;
    auto prev = base::RecordDelta2(l);
    ASSERT_TRUE(prev.has_value()) << "dim " << l;
    EXPECT_GT(r.lit.ToRat(), prev->ToRat()) << "dim " << l;
  }
  // The paper's decimal values.
  EXPECT_NEAR(std::sqrt(lit(35, 42).ToDouble()), 106.657659346450, 1e-9);
  EXPECT_NEAR(std::sqrt(lit(34, 42).ToDouble()), 61.578828334808, 1e-9);
  EXPECT_NEAR(std::sqrt(lit(32, 40).ToDouble()), 41.052552223206, 1e-9);
}

} // namespace
} // namespace antipode::core
