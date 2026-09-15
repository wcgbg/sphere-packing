#include "sphere_packing/lattices/leech.h"

#include "sphere_packing/base/exact.h"
#include "sphere_packing/linalg/lattice_ops.h"
#include "sphere_packing/linalg/linalg.h"

#include "gtest/gtest.h"

namespace antipode::lattices {
namespace {

TEST(Leech, BasisIsUnimodularScaled) {
  const IntMat &b = LeechBasis();
  ASSERT_EQ(b.Rows(), 24);
  // Actual Gram = Gram_int / 8; det of actual Gram = 1 (unimodular), so
  // det(Gram_int) = 8^24 = 2^72.
  EXPECT_EQ(linalg::Det(linalg::Gram(b)), IPow(Int(2), 72));
}

TEST(Leech, BasisRowsAreLeechVectors) {
  const IntMat &b = LeechBasis();
  for (long i = 0; i < b.Rows(); ++i)
    EXPECT_TRUE(InLeech(b.RowVec(i)));
}

TEST(Leech, MinimalNorm) {
  EXPECT_EQ(linalg::MinNorm2Enumerated(LeechBasis()), Int(32));
}

TEST(Leech, MinimalVectorCountAndShapes) {
  const auto &mins = LeechMinimalVectors();
  EXPECT_EQ(mins.size(), 196560u);

  int type2 = 0, type4 = 0, type3 = 0, other = 0;
  for (const IntVec &v : mins) {
    ASSERT_EQ(Norm2(v), Int(32));
    ASSERT_TRUE(InLeech(v));
    int c2 = 0, c4 = 0, c3 = 0, c1 = 0, c0 = 0;
    for (long i = 0; i < v.size(); ++i) {
      Int ax = abs(v[i]);
      if (ax == 0)
        ++c0;
      else if (ax == 1)
        ++c1;
      else if (ax == 2)
        ++c2;
      else if (ax == 3)
        ++c3;
      else if (ax == 4)
        ++c4;
    }
    if (c2 == 8 && c0 == 16)
      ++type2;
    else if (c4 == 2 && c0 == 22)
      ++type4;
    else if (c3 == 1 && c1 == 23)
      ++type3;
    else
      ++other;
  }
  EXPECT_EQ(type2, 97152); // (2^8, 0^16): 759 octads * 128
  EXPECT_EQ(type4, 1104);  // (+-4^2, 0^22): C(24,2)*4
  EXPECT_EQ(type3, 98304); // (+-3, +-1^23): 24 * 2^12
  EXPECT_EQ(other, 0);
}

// The octad section is sqrt(2)E8: actual Gram 2 * Cartan(E8), determinant
// 2^8 = 256 (the smallest an 8-dimensional Leech section can have, by the
// Hermite bound 4^8 / gamma_8^8), minimal norm 4, and its rank-6 and rank-7
// prefixes are sqrt(2)E6 and sqrt(2)E7.
TEST(Leech, Sqrt2E8OnAnOctad) {
  const IntMat b = IntMat::FromRows(LeechSqrt2ERows(8));
  ASSERT_EQ(b.Rows(), 8);
  ASSERT_EQ(b.Cols(), kLeechDim);
  const IntMat g = linalg::ActualGram(b, Int(8));
  EXPECT_EQ(linalg::Det(g), Int(256));
  for (int i = 0; i < 8; ++i) {
    EXPECT_EQ(g(i, i), Int(4));
    for (int j = 0; j < 8; ++j)
      EXPECT_EQ(g(i, j) % Int(2), Int(0)); // 2 * Cartan
  }
  EXPECT_TRUE(linalg::EnumerateGramVectorsFloat(g, Int(2)).empty());
  EXPECT_EQ(linalg::Det(linalg::ActualGram(IntMat::FromRows(LeechSqrt2ERows(7)),
                                           Int(8))),
            Int(2 * 128)); // sqrt(2)E7: 2^7 * det E7
  EXPECT_EQ(linalg::Det(linalg::ActualGram(IntMat::FromRows(LeechSqrt2ERows(6)),
                                           Int(8))),
            Int(3 * 64)); // sqrt(2)E6: 2^6 * det E6
  // Only 24 coordinates are touched, on one octad.
  int support = 0;
  for (int j = 0; j < kLeechDim; ++j) {
    bool used = false;
    for (int i = 0; i < 8; ++i)
      used = used || b(i, j) != Int(0);
    support += used;
  }
  EXPECT_EQ(support, 8);
}

} // namespace
} // namespace antipode::lattices
