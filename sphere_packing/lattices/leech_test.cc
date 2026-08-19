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

} // namespace
} // namespace antipode::lattices
