#include "antipode/core/gram_search.h"

#include "antipode/lattices/leech.h"
#include "antipode/linalg/linalg.h"

#include "gtest/gtest.h"

namespace antipode {
namespace {

// Scale an actual Gram matrix into Leech (scale = 8) dot-product units.
IntMat Scaled8(const IntMat &actual) {
  IntMat g(actual.Rows(), actual.Cols());
  fmpz_mat_scalar_mul_si(g.raw(), actual.raw(), 8); // g = 8 * actual
  return g;
}

// Realizing a target Gram matrix from the Leech minimal vectors reproduces that
// Gram exactly and yields a saturated section.
void ExpectRealizes(const IntMat &actual_k) {
  const IntMat target = Scaled8(actual_k);
  IntMat vecs = FindSectionInPool(LeechMinimalVectors(), target, LeechBasis(),
                                  /*max_start=*/1);
  ASSERT_FALSE(vecs.Empty()) << "no realization found";
  EXPECT_EQ(Gram(vecs), target);
  // Saturated: Lambda intersect span(vecs) has the same covolume.
  IntMat l = IntersectOrthogonal(LeechBasis(), vecs);
  IntMat k_sat = IntersectOrthogonal(LeechBasis(), l);
  EXPECT_EQ(Det(Gram(k_sat)), Det(Gram(vecs)));
}

TEST(GramSearch, A20Section) {
  // K = 5I - J (4x4): four minimal vectors, pairwise inner product -1.
  ExpectRealizes(
      {{4, -1, -1, -1}, {-1, 4, -1, -1}, {-1, -1, 4, -1}, {-1, -1, -1, 4}});
}

TEST(GramSearch, A21Section) {
  ExpectRealizes({{4, -2, -1}, {-2, 4, -1}, {-1, -1, 4}});
}

TEST(GramSearch, A19Section) {
  ExpectRealizes({{4, 0, 0, -1, -1},
                  {0, 4, 0, -2, -1},
                  {0, 0, 4, -1, -2},
                  {-1, -2, -1, 4, 0},
                  {-1, -1, -2, 0, 4}});
}

TEST(GramSearch, SumVectorNorm6) {
  // A norm-6 Leech vector (scaled 48) as a sum of two minimal vectors.
  IntVec v = FindSumVector(LeechMinimalVectors(), Int(48));
  ASSERT_FALSE(v.empty());
  EXPECT_EQ(Norm2(v), Int(48));
  EXPECT_TRUE(InLeech(v));
}

// M9: a planted unsaturated hit -- the pool holds only 2v for a minimal v, so
// the 1x1 target [4*32] is hit by a tuple whose span meets Leech in the finer
// Zv. Default mode rejects it; saturate-hits mode returns the saturation
// (basis +-v, det 32 < 128) and reports it did so.
TEST(GramSearch, SaturateHitsReturnsSaturation) {
  const IntVec &v = LeechMinimalVectors()[0];
  IntVec two_v(v.size());
  _fmpz_vec_scalar_mul_si(two_v.data(), v.data(), v.size(), 2); // two_v = 2v
  const std::vector<IntVec> pool = {two_v};
  IntMat target = {{128}}; // Norm2(2v) = 4 * 32

  EXPECT_TRUE(FindSectionInPool(pool, target, LeechBasis()).Empty());

  SectionSearchOptions opts;
  opts.saturate_hits = true;
  bool was_saturated = false;
  opts.was_saturated = &was_saturated;
  IntMat sat = FindSectionInPool(pool, target, LeechBasis(), opts);
  ASSERT_FALSE(sat.Empty());
  EXPECT_TRUE(was_saturated);
  ASSERT_EQ(sat.Rows(), 1);
  EXPECT_EQ(Norm2(sat.RowVec(0)), Int(32));
}

} // namespace
} // namespace antipode
