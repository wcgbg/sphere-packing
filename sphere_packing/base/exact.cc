#include "sphere_packing/base/exact.h"

#include "absl/log/check.h"

#include <algorithm>
#include <cmath>
#include <sstream>

namespace antipode::base {

Int IPow(const Int &base, unsigned long exp) {
  Int r;
  fmpz_pow_ui(r.raw(), base.raw(), exp);
  return r;
}

Rat RPow(const Rat &base, long exp) {
  CHECK(base != 0) << "RPow: zero base";
  Rat r;
  fmpq_pow_si(r.raw(), base.raw(), exp);
  return r;
}

Rat SqrtUpper(const Rat &x) {
  CHECK(x >= 0) << "SqrtUpper: negative argument " << x.get_str();
  if (x == 0)
    return Rat(0);
  // With D = 2^32 and N = ceil(x * D^2), r = floor(sqrt(N)) + 1 satisfies
  // r^2 > N >= x*D^2, hence (r/D)^2 > x.
  const Int d = IPow(Int(2), 32);
  Int n;
  fmpz_mul(n.raw(), x.get_num().raw(), d.raw());    // n = num * D
  fmpz_mul(n.raw(), n.raw(), d.raw());              // n = num * D^2
  fmpz_cdiv_q(n.raw(), n.raw(), x.get_den().raw()); // n = ceil(num*D^2/den)
  Int r;
  fmpz_sqrt(r.raw(), n.raw()); // r = floor(sqrt(n))
  r += 1;
  return Rat(r, d);
}

Int Dot(const IntVec &a, const IntVec &b) {
  CHECK_EQ(a.size(), b.size());
  return Dot(a.data(), b.data(), a.size());
}

Int Norm2(const IntVec &a) { return Dot(a.data(), a.data(), a.size()); }

Int Dot(const fmpz *a, const fmpz *b, long n) {
  fmpz_t s;
  fmpz_init(s);
  _fmpz_vec_dot(s, a, b, n);
  Int r = ToInt(s);
  fmpz_clear(s);
  return r;
}

Rat Dot(const RatVec &a, const RatVec &b) {
  CHECK_EQ(a.size(), b.size());
  fmpq_t s;
  fmpq_init(s);
  _fmpq_vec_dot(s, a.data(), b.data(), a.size());
  Rat r = ToRat(s);
  fmpq_clear(s);
  return r;
}

namespace {
// Trial division of a positive integer into small prime factors, accumulating
// into e (prime -> exponent) with a sign multiplier `mult` (+1 numerator, -1
// denominator). Aborts if any factor exceeds the trial bound.
void FactorInto(Int n, long mult, std::map<long, long> *e) {
  CHECK(n > 0) << "Factored: non-positive value " << n.get_str();
  for (long p = 2; Int(p) * p <= n; p += (p == 2 ? 1 : 2)) {
    while (n % p == 0) {
      (*e)[p] += mult;
      n /= p;
    }
  }
  if (n > 1) {
    CHECK(n.fits_slong_p())
        << "Factored: residual prime too large: " << n.get_str();
    (*e)[n.get_si()] += mult;
  }
}
} // namespace

Factored Factored::FromInt(const Int &n) {
  Factored f;
  FactorInto(n, +1, &f.e_);
  return f;
}

Factored Factored::FromRat(const Rat &r) {
  CHECK(r > 0) << "Factored: non-positive rational";
  Factored f;
  FactorInto(r.get_num(), +1, &f.e_);
  FactorInto(r.get_den(), -1, &f.e_);
  for (auto it = f.e_.begin(); it != f.e_.end();)
    it = (it->second == 0) ? f.e_.erase(it) : std::next(it);
  return f;
}

Factored Factored::PrimePower(long p, long exp) {
  Factored f;
  if (exp != 0)
    f.e_[p] = exp;
  return f;
}

Factored &Factored::operator*=(const Factored &o) {
  for (const auto &[p, exp] : o.e_) {
    long v = (e_[p] += exp);
    if (v == 0)
      e_.erase(p);
  }
  return *this;
}

Factored &Factored::operator/=(const Factored &o) {
  for (const auto &[p, exp] : o.e_) {
    long v = (e_[p] -= exp);
    if (v == 0)
      e_.erase(p);
  }
  return *this;
}

Factored Factored::Pow(long k) const {
  Factored f;
  if (k != 0)
    for (const auto &[p, exp] : e_)
      f.e_[p] = exp * k;
  return f;
}

Rat Factored::ToRat() const {
  Rat num = 1, den = 1;
  for (const auto &[p, exp] : e_) {
    if (exp > 0)
      num *= IPow(Int(p), exp);
    else
      den *= IPow(Int(p), -exp);
  }
  return num / den;
}

double Factored::ToDouble() const {
  double r = 1.0;
  for (const auto &[p, exp] : e_)
    r *= std::pow(static_cast<double>(p), exp);
  return r;
}

namespace {
// Render prod over primes with exponent transform f(exp), splitting into
// numerator (positive transformed exponent) and denominator (negative).
std::string RenderFactored(const std::map<long, long> &e, bool sqrt) {
  auto term = [&](long p, double x) {
    std::ostringstream t;
    t << p;
    if (x != 1.0) {
      t << "^";
      // integer or half-integer display
      if (x == static_cast<long>(x))
        t << static_cast<long>(x);
      else
        t << x; // e.g. 10.5
    }
    return t.str();
  };
  std::ostringstream num, den;
  int nnum = 0, nden = 0;
  for (const auto &[p, exp] : e) {
    double x = sqrt ? exp / 2.0 : static_cast<double>(exp);
    if (x > 0) {
      if (nnum++)
        num << " * ";
      num << term(p, x);
    } else if (x < 0) {
      if (nden++)
        den << " * ";
      den << term(p, -x);
    }
  }
  std::string ns = nnum ? num.str() : "1";
  if (nden == 0)
    return ns;
  return ns + " / (" + den.str() + ")";
}
} // namespace

std::string Factored::ToString() const { return RenderFactored(e_, false); }
std::string Factored::ToStringSqrt() const { return RenderFactored(e_, true); }

} // namespace antipode::base
