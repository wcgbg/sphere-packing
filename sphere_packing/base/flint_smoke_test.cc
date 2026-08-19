// Smoke test for the brew-FLINT Bazel wiring: exercises fmpz_mat/fmpq
// basics and, critically, the FLINT<->GMP boundary. The mpz roundtrip with
// huge values would corrupt the heap if two GMP copies with different
// allocators ended up in the binary (see third_party/gmp.BUILD), so this
// doubles as the single-GMP canary.
// gmp.h must precede any flint header: FLINT 3 only declares the mpz/mpq
// interop functions (fmpz_get_mpz etc.) when __GMP_H__ is already defined.
#include "gmpxx.h"

#include "flint/flint.h"
#include "flint/fmpq.h"
#include "flint/fmpz.h"
#include "flint/fmpz_mat.h"

#include "gtest/gtest.h"

namespace {

TEST(FlintSmoke, Version) { EXPECT_GE(__FLINT_VERSION, 3); }

TEST(FlintSmoke, FmpzMatDet) {
  fmpz_mat_t m;
  fmpz_mat_init(m, 2, 2);
  fmpz_set_si(fmpz_mat_entry(m, 0, 0), 5);
  fmpz_set_si(fmpz_mat_entry(m, 0, 1), -1);
  fmpz_set_si(fmpz_mat_entry(m, 1, 0), -1);
  fmpz_set_si(fmpz_mat_entry(m, 1, 1), 5);
  fmpz_t d;
  fmpz_init(d);
  fmpz_mat_det(d, m);
  EXPECT_EQ(fmpz_get_si(d), 24);
  fmpz_clear(d);
  fmpz_mat_clear(m);
}

TEST(FlintSmoke, MpzRoundtripHuge) {
  // 2^400 + 17: forces multi-limb allocation on both sides of the boundary.
  mpz_class big = mpz_class(1) << 400;
  big += 17;
  fmpz_t f;
  fmpz_init(f);
  fmpz_set_mpz(f, big.get_mpz_t());
  fmpz_mul(f, f, f); // grow limbs inside FLINT
  mpz_class back;
  fmpz_get_mpz(back.get_mpz_t(), f);
  fmpz_clear(f);
  EXPECT_EQ(back, big * big);
}

TEST(FlintSmoke, FmpqCanonical) {
  fmpq_t q;
  fmpq_init(q);
  fmpq_set_si(q, 6, 8);
  fmpz_t num, den;
  fmpz_init(num);
  fmpz_init(den);
  fmpz_set(num, fmpq_numref(q));
  fmpz_set(den, fmpq_denref(q));
  EXPECT_EQ(fmpz_get_si(num), 3);
  EXPECT_EQ(fmpz_get_si(den), 4);
  fmpz_clear(num);
  fmpz_clear(den);
  fmpq_clear(q);
}

} // namespace
