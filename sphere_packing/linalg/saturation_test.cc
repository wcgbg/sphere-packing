// Saturation on explicit small lattices. L1 cannot see lattices/, so the
// Leech-ambient smoke checks stay in search/section_search_test.cc.
#include "sphere_packing/linalg/saturation.h"

#include "sphere_packing/base/exact.h"
#include "sphere_packing/linalg/linalg.h"

#include "gtest/gtest.h"

#include <initializer_list>
#include <utility>
#include <vector>

namespace antipode::linalg {
namespace {

IntMat Rows(std::initializer_list<std::initializer_list<long>> rows) {
  std::vector<IntVec> v;
  for (const auto &r : rows) {
    IntVec x(static_cast<long>(r.size()));
    long i = 0;
    for (long e : r)
      x.Set(i++, e);
    v.push_back(std::move(x));
  }
  return IntMat::FromRows(v);
}

// Same lattice iff the canonical HNF bases agree.
void ExpectSameLattice(const IntMat &a, const IntMat &b) {
  EXPECT_EQ(HermiteBasis(a), HermiteBasis(b));
}

// An imprimitive tuple must be repaired: 2*e0 spans index 2 in Z*e0, and the
// saturation is e0 itself. This is the failure the antipode construction
// cannot tolerate -- an unsaturated K inflates det K and understates delta.
TEST(Saturation, RepairsImprimitiveTuple) {
  const IntMat z3 = IntMat::Identity(3);
  const IntMat sat = SaturateSection(z3, Rows({{2, 0, 0}}));
  ASSERT_EQ(sat.Rows(), 1);
  ExpectSameLattice(sat, Rows({{1, 0, 0}}));
}

// A tuple spanning a plane at index 3 saturates to the full plane.
TEST(Saturation, RepairsImprimitivePlane) {
  const IntMat z3 = IntMat::Identity(3);
  const IntMat sat = SaturateSection(z3, Rows({{3, 0, 0}, {0, 3, 0}}));
  ASSERT_EQ(sat.Rows(), 2);
  ExpectSameLattice(sat, Rows({{1, 0, 0}, {0, 1, 0}}));
  EXPECT_EQ(Det(Gram(sat)), Int(1));
}

// Saturating an already-saturated tuple changes nothing.
TEST(Saturation, IsIdempotent) {
  const IntMat z3 = IntMat::Identity(3);
  const IntMat once = SaturateSection(z3, Rows({{2, 4, 0}, {0, 6, 0}}));
  const IntMat twice = SaturateSection(z3, once);
  ExpectSameLattice(once, twice);
}

// A rank-deficient tuple yields the saturation of its actual span, not a
// matrix of the tuple's row count.
TEST(Saturation, DropsRankDeficientTuples) {
  const IntMat z3 = IntMat::Identity(3);
  const IntMat sat = SaturateSection(z3, Rows({{1, 1, 0}, {2, 2, 0}}));
  EXPECT_EQ(sat.Rows(), 1);
  ExpectSameLattice(sat, Rows({{1, 1, 0}}));
}

// The invariant that licenses two entry points: SaturateReduced returns a
// DIFFERENT basis of the SAME lattice. Collapsing them would either change the
// published section bases or reintroduce coefficient blow-up in the search.
TEST(Saturation, ReducedSpansTheSameLattice) {
  const IntMat z3 = IntMat::Identity(3);
  const IntMat tuple = Rows({{7, 13, 0}, {3, 5, 0}});
  const LatticeSaturator s(z3);
  const IntMat raw = s.Saturate(tuple);
  const IntMat red = s.SaturateReduced(tuple);
  ASSERT_EQ(raw.Rows(), red.Rows());
  ExpectSameLattice(raw, red);
  EXPECT_EQ(Det(Gram(raw)), Det(Gram(red)));
}

// The cached class and the one-shot free function must agree exactly.
TEST(Saturation, CachedMatchesOneShot) {
  const IntMat z4 = IntMat::Identity(4);
  const IntMat tuple = Rows({{2, 0, 2, 0}, {0, 4, 0, 4}});
  EXPECT_EQ(LatticeSaturator(z4).Saturate(tuple), SaturateSection(z4, tuple));
}

// The content check agrees with the saturation: a tuple is reported saturated
// exactly when saturating it is a no-op.
TEST(Saturation, IsSaturatedSectionAgreesWithSaturate) {
  const IntMat z3 = IntMat::Identity(3);
  const RatMat inv = RationalInverse(z3);
  const IntMat prim = Rows({{1, 2, 0}});
  const IntMat imprim = Rows({{2, 4, 0}});
  EXPECT_TRUE(IsSaturatedSection(prim, inv));
  EXPECT_FALSE(IsSaturatedSection(imprim, inv));
  ExpectSameLattice(SaturateSection(z3, imprim), prim);
}

// Cross-check against the slow reference: Lambda cap span(tuple) is also what
// IntersectOrthogonal computes via the orthogonal complement, on a lattice
// small enough to afford it. CLAUDE.md keeps the content check because this
// route is unaffordable in dim 48.
TEST(Saturation, MatchesIntersectOrthogonalOnZ5) {
  const IntMat z5 = IntMat::Identity(5);
  const IntMat tuple = Rows({{2, 2, 0, 0, 0}, {0, 3, 3, 0, 0}});
  const IntMat sat = SaturateSection(z5, tuple);
  // The complement of the complement of span(tuple), intersected with Z^5.
  const IntMat perp = IntersectOrthogonal(z5, tuple);
  const IntMat back = IntersectOrthogonal(z5, perp);
  ExpectSameLattice(sat, back);
}

} // namespace
} // namespace antipode::linalg
