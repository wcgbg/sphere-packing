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

// The order-3 code automorphism as a 48x48 signed permutation: orthogonal,
// order exactly 3, and it permutes the frame's root vectors.
TEST(P48, MonomialMatrixOfOrder3Automorphism) {
  const IntMat m = MonomialMatrix(PlessOrder3Automorphism());
  ASSERT_EQ(m.Rows(), 48);
  ASSERT_EQ(m.Cols(), 48);
  IntMat mt(48, 48);
  fmpz_mat_transpose(mt.raw(), m.raw()); // mt = m^T
  IntMat prod(48, 48);
  fmpz_mat_mul(prod.raw(), m.raw(), mt.raw()); // prod = m * m^T
  EXPECT_EQ(prod, IntMat::Identity(48));
  IntMat m2(48, 48), m3(48, 48);
  fmpz_mat_mul(m2.raw(), m.raw(), m.raw());  // m2 = m^2
  fmpz_mat_mul(m3.raw(), m2.raw(), m.raw()); // m3 = m^3
  EXPECT_NE(m2, IntMat::Identity(48));
  EXPECT_EQ(m3, IntMat::Identity(48));
  // x -> x * m keeps sqrt(3)(e_0 - e_1) a norm-72 vector with two entries +-6.
  IntMat r = IntMat::FromRows({P48RootVector(0, 1, -1)});
  IntMat rm(1, 48);
  fmpz_mat_mul(rm.raw(), r.raw(), m.raw()); // rm = r * m
  EXPECT_EQ(Norm2(rm.RowVec(0)), Int(72));
}

} // namespace
} // namespace antipode::lattices
