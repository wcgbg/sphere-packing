#include "sphere_packing/lattices/p48pq.h"

#include "sphere_packing/base/exact.h"
#include "sphere_packing/lattices/ternary_codes.h"
#include "sphere_packing/linalg/lattice_ops.h"
#include "sphere_packing/linalg/linalg.h"

#include "gtest/gtest.h"

namespace antipode::lattices {
namespace {

// BuildP48 internally verifies even/unimodular, no norm-2, that the discarded
// neighbour is shorter, and exhibits a norm-6 vector; here we re-check the
// returned lattice's shape and even-unimodularity.
TEST(P48, PlessGivesEvenUnimodular) {
  P48Lattice p = BuildP48(PlessSymmetryCode(), "P48p");
  ASSERT_EQ(p.basis.Rows(), 48);

  // Unimodular in units 1/(2 sqrt 3): det(Gram_int) = 12^48.
  EXPECT_EQ(linalg::Det(linalg::Gram(p.basis)), IPow(Int(12), 48));

  // Even: actual Gram integral with even diagonal.
  IntMat g = linalg::Gram(p.basis);
  for (int i = 0; i < 48; ++i) {
    EXPECT_EQ(g(i, i) % 24, Int(0)); // norm even => Dot divisible by 24
    for (int j = 0; j < 48; ++j)
      EXPECT_EQ(g(i, j) % 12, Int(0));
  }

  // No norm-2 vector (fast); min norm 6 rests on this plus the deterministic
  // neighbour choice. (The full norm-4 rule-out is the separate slow test.)
  EXPECT_FALSE(linalg::HasShortVector(p.basis, Int(24)));
}

} // namespace
} // namespace antipode::lattices
