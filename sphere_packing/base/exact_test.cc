#include "sphere_packing/base/exact.h"

#include "gtest/gtest.h"

#include <cmath>

namespace antipode::base {
namespace {

// Division and modulo truncate toward zero, exactly like the old mpz_class
// (and C) -- the Euclidean-echelon oracle and parity checks depend on it.
TEST(Exact, IntTruncatedDivision) {
  EXPECT_EQ(Int(-7) / Int(2), Int(-3));
  EXPECT_EQ(Int(-7) % Int(2), Int(-1));
  EXPECT_EQ(Int(7) / Int(-2), Int(-3));
  EXPECT_EQ(Int(7) % Int(-2), Int(1));
  EXPECT_EQ(Int(-7) / Int(-2), Int(3));
  EXPECT_EQ(Int(-7) % Int(-2), Int(-1));
}

TEST(Exact, IntStringFitsAbs) {
  Int big("123456789012345678901234567890");
  EXPECT_EQ(big.get_str(), "123456789012345678901234567890");
  EXPECT_FALSE(big.fits_slong_p());
  EXPECT_TRUE(Int(-5).fits_slong_p());
  EXPECT_EQ(Int(-5).get_si(), -5);
  EXPECT_EQ(abs(Int(-5)), Int(5));
  EXPECT_EQ(big + Int(1) - Int(1), big);
}

// Rat is always canonical (lowest terms, positive denominator) -- an fmpq
// invariant; there is no canonicalize() to forget.
TEST(Exact, RatAlwaysCanonical) {
  EXPECT_EQ(Rat(6, 8).get_num(), Int(3));
  EXPECT_EQ(Rat(6, 8).get_den(), Int(4));
  Rat r = Rat(2) / Rat(-4);
  EXPECT_EQ(r.get_num(), Int(-1));
  EXPECT_EQ(r.get_den(), Int(2));
  EXPECT_EQ(r.get_str(), "-1/2");
  EXPECT_EQ(Rat(8, 4).get_str(), "2");
  EXPECT_EQ(Rat("3/4"), Rat(3, 4));
  EXPECT_EQ(Rat("6/8"), Rat(3, 4)); // parse canonicalizes
  EXPECT_LT(Rat(1, 3), Rat(1, 2));
}

TEST(Exact, IntPow) {
  EXPECT_EQ(IPow(Int(2), 10), Int(1024));
  EXPECT_EQ(IPow(Int(7), 3), Int(343));
  EXPECT_EQ(IPow(Int(5), 0), Int(1));
}

TEST(Exact, RatPow) {
  EXPECT_EQ(RPow(Rat(3, 2), 2), Rat(9, 4));
  EXPECT_EQ(RPow(Rat(2, 3), -2), Rat(9, 4));
  EXPECT_EQ(RPow(Rat(5), 0), Rat(1));
}

// The whole point is the guarantee y*y >= x: the k=2 sweep prunes on bounds
// containing square roots, and a bound that rounded *down* would drop cells.
TEST(Exact, SqrtUpperIsCertified) {
  const Rat eps(1, 1L << 31); // the absolute slack guaranteed by the header
  auto check = [&](const Rat &x) {
    const Rat y = SqrtUpper(x);
    EXPECT_GT(y, Rat(0)) << x.get_str();
    EXPECT_GE(y * y, x) << x.get_str(); // certified upper bound
    if (y > eps) {
      // and y <= sqrt(x) + eps
      EXPECT_LE((y - eps) * (y - eps), x) << x.get_str();
    }
  };

  EXPECT_EQ(SqrtUpper(Rat(0)), Rat(0));
  for (long num = 1; num <= 40; ++num)
    for (long den : {1L, 3L, 7L, 1000003L})
      check(Rat(num, den));
  check(Rat(4)); // exact squares are still upper bounds
  check(Rat(9, 16));
  check(RPow(Rat(10), 30));  // large
  check(RPow(Rat(10), -30)); // and tiny stay certified
}

TEST(Exact, DotAndNorm) {
  IntVec a = {1, 2, 3};
  IntVec b = {4, 5, 6};
  EXPECT_EQ(Dot(a, b), Int(32));
  EXPECT_EQ(Norm2(a), Int(14));
}

TEST(Exact, FactoredFromInt) {
  Factored f = Factored::FromInt(Int(64));
  EXPECT_EQ(f.ToRat(), Rat(64));
  EXPECT_EQ(f.ToString(), "2^6");

  Factored g = Factored::FromInt(Int(35)); // 5 * 7
  EXPECT_EQ(g.ToRat(), Rat(35));

  Factored one = Factored::FromInt(Int(1));
  EXPECT_EQ(one.ToRat(), Rat(1));
  EXPECT_EQ(one.ToString(), "1");
}

TEST(Exact, FactoredFromRat) {
  Factored f = Factored::FromRat(Rat(7, 2));
  EXPECT_EQ(f.ToRat(), Rat(7, 2));
  Factored g = Factored::FromRat(Rat(12, 1)); // 2^2 * 3
  EXPECT_EQ(g.ToRat(), Rat(12));
}

TEST(Exact, FactoredArithmetic) {
  Factored f = Factored::PrimePower(7, 20);
  f /= Factored::PrimePower(2, 62);
  EXPECT_EQ(f.ToRat(), Rat(IPow(Int(7), 20), IPow(Int(2), 62)));
  // Square root display: half the exponents.
  EXPECT_EQ(f.ToStringSqrt(), "7^10 / (2^31)");
  EXPECT_EQ(f.ToString(), "7^20 / (2^62)");

  Factored p = Factored::PrimePower(3, 2);
  EXPECT_EQ(p.Pow(3).ToRat(), Rat(IPow(Int(3), 6)));
}

// The V20 center density: delta^2 = 7^20 / 2^62, so delta = 7^10 / 2^31.
TEST(Exact, V20CenterDensityShape) {
  // delta^2 = s^2 * ((mu-beta)/4)^l / detL, with s=4, mu-beta=7/2, l=20,
  // detL=64.
  Rat mu_minus_beta(7, 2);
  Rat rho2 = mu_minus_beta / 4; // = 7/8
  Rat delta2 = Rat(16) * RPow(rho2, 20) / Rat(64);
  Factored f = Factored::FromRat(delta2);
  EXPECT_EQ(f.ToRat(), Rat(IPow(Int(7), 20), IPow(Int(2), 62)));
  EXPECT_EQ(f.ToStringSqrt(), "7^10 / (2^31)");
  EXPECT_NEAR(std::sqrt(delta2.get_d()), 0.13154, 1e-4);
}

// Half-integer exponent display, as in the paper's 3^10.5.
TEST(Exact, FactoredSqrtHalfInteger) {
  // 11^22 / (2^46 3^21): sqrt is 11^11 / (2^23 3^10.5).
  Factored f = Factored::PrimePower(11, 22);
  f /= Factored::PrimePower(2, 46);
  f /= Factored::PrimePower(3, 21);
  EXPECT_EQ(f.ToStringSqrt(), "11^11 / (2^23 * 3^10.5)");
}

} // namespace
} // namespace antipode::base
