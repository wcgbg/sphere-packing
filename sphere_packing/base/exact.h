// Exact arithmetic building blocks for the antipode construction.
//
// All lattice work is done in scaled integer coordinates (Leech vectors as
// integer 24-tuples in units 1/sqrt(8), P48 vectors as integer 48-tuples in
// units 1/(2 sqrt(3))), so every Gram entry, determinant and squared distance
// is an exact rational.
//
// Representation: everything is FLINT-backed. Int/Rat are RAII wrappers over
// fmpz_t/fmpq_t (small values < 2^62 live inline in one word, no heap), and
// IntMat/RatMat own an fmpz_mat_t/fmpq_mat_t while IntVec/RatVec own
// contiguous fmpz*/fmpq* blocks, so FLINT's exact linear algebra applies
// directly. The wrappers keep the gmpxx method names (get_str, get_d, get_si,
// get_num, get_den, fits_slong_p) from the earlier mpz_class/mpq_class era.
// Division and modulo on Int TRUNCATE toward zero (fmpz_tdiv), exactly like
// mpz_class and C; Rat is always canonical (fmpq invariant), so there is no
// canonicalize().
//
// These wrapper TYPES are the canonical currency: application code declares
// Int/Rat/IntVec/RatVec/IntMat/RatMat, never raw fmpz_t/fmpq_t/fmpz_mat_t/
// fmpq_mat_t. Raw FLINT is confined to (1) this file, (2) the fplll boundary in
// lattice_ops.cc, and (3) one FLINT-algorithm call inside each linalg.cc
// function (fmpz_mat_det/inv/hnf/...). A FLINT function may still be *called*
// on a wrapper via its accessors (the QuadForm idiom) where that avoids an
// allocation a value-returning operator would add.
//
// Entry access convention: reads return Int/Rat by value (cheap: one inline
// word for small values), writes go through Set()/AddScaled(), and
// performance-sensitive code uses the raw fmpz*/fmpq* accessors (data(), at(),
// Entry(), RowPtr()) with FLINT functions in place (no extra allocation).
#pragma once

// gmp.h must precede every FLINT header: FLINT 3 only declares the mpz/mpq
// interop functions (fmpz_get_mpz, ...) when __GMP_H__ is already defined.
// The fplll boundary (lattice_ops.cc) needs them.
#include "gmp.h"

#include "flint/flint.h"
#include "flint/fmpq.h"
#include "flint/fmpq_mat.h"
#include "flint/fmpq_vec.h"
#include "flint/fmpz.h"
#include "flint/fmpz_mat.h"
#include "flint/fmpz_vec.h"

#include <initializer_list>
#include <map>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

namespace antipode::base {

// An arbitrary-precision integer owning an fmpz_t.
class Int {
public:
  Int() { fmpz_init(v_); }
  Int(long x) { fmpz_init_set_si(v_, x); } // implicit on purpose
  explicit Int(const std::string &s) {
    fmpz_init(v_);
    if (fmpz_set_str(v_, s.c_str(), 10) != 0)
      flint_throw(FLINT_ERROR, "Int: bad integer literal");
  }
  Int(const Int &o) { fmpz_init_set(v_, o.v_); }
  Int(Int &&o) noexcept {
    fmpz_init(v_);
    fmpz_swap(v_, o.v_);
  }
  Int &operator=(const Int &o) {
    fmpz_set(v_, o.v_);
    return *this;
  }
  Int &operator=(Int &&o) noexcept {
    fmpz_swap(v_, o.v_);
    return *this;
  }
  Int &operator=(long x) {
    fmpz_set_si(v_, x);
    return *this;
  }
  ~Int() { fmpz_clear(v_); }

  fmpz *raw() { return v_; }
  const fmpz *raw() const { return v_; }

  Int &operator+=(const Int &o) {
    fmpz_add(v_, v_, o.v_);
    return *this;
  }
  Int &operator-=(const Int &o) {
    fmpz_sub(v_, v_, o.v_);
    return *this;
  }
  Int &operator*=(const Int &o) {
    fmpz_mul(v_, v_, o.v_);
    return *this;
  }
  // Truncated (toward-zero) division/modulo, matching mpz_class and C.
  Int &operator/=(const Int &o) {
    fmpz_tdiv_q(v_, v_, o.v_);
    return *this;
  }
  Int &operator%=(const Int &o) {
    fmpz_t q;
    fmpz_init(q);
    fmpz_tdiv_qr(q, v_, v_, o.v_);
    fmpz_clear(q);
    return *this;
  }

  friend Int operator+(Int a, const Int &b) { return a += b; }
  friend Int operator-(Int a, const Int &b) { return a -= b; }
  friend Int operator*(Int a, const Int &b) { return a *= b; }
  friend Int operator/(Int a, const Int &b) { return a /= b; }
  friend Int operator%(Int a, const Int &b) { return a %= b; }
  friend Int operator-(const Int &a) {
    Int r;
    fmpz_neg(r.v_, a.v_);
    return r;
  }

  friend bool operator==(const Int &a, const Int &b) {
    return fmpz_equal(a.v_, b.v_);
  }
  friend bool operator!=(const Int &a, const Int &b) { return !(a == b); }
  friend bool operator<(const Int &a, const Int &b) {
    return fmpz_cmp(a.v_, b.v_) < 0;
  }
  friend bool operator>(const Int &a, const Int &b) { return b < a; }
  friend bool operator<=(const Int &a, const Int &b) { return !(b < a); }
  friend bool operator>=(const Int &a, const Int &b) { return !(a < b); }

  std::string get_str() const {
    char *s = fmpz_get_str(nullptr, 10, v_);
    std::string r(s);
    flint_free(s);
    return r;
  }
  double get_d() const { return fmpz_get_d(v_); }
  bool fits_slong_p() const { return fmpz_fits_si(v_); }
  long get_si() const { return fmpz_get_si(v_); }

  friend std::ostream &operator<<(std::ostream &out, const Int &a) {
    return out << a.get_str();
  }

private:
  fmpz_t v_;
};

inline Int abs(const Int &a) {
  Int r;
  fmpz_abs(r.raw(), a.raw());
  return r;
}

// An arbitrary-precision rational owning an fmpq_t. Always canonical
// (lowest terms, positive denominator) -- an fmpq invariant.
class Rat {
public:
  Rat() { fmpq_init(v_); }
  Rat(long x) { // implicit on purpose
    fmpq_init(v_);
    fmpq_set_si(v_, x, 1);
  }
  Rat(const Int &x) { // implicit on purpose
    fmpq_init(v_);
    fmpq_set_fmpz(v_, x.raw());
  }
  Rat(long num, long den) {
    fmpq_init(v_);
    fmpq_set_si(v_, num, den); // canonicalizes
  }
  Rat(const Int &num, const Int &den) {
    fmpq_init(v_);
    fmpq_set_fmpz_frac(v_, num.raw(), den.raw()); // canonicalizes
  }
  explicit Rat(const std::string &s) { // "p/q" or "p"
    fmpq_init(v_);
    if (fmpq_set_str(v_, s.c_str(), 10) != 0)
      flint_throw(FLINT_ERROR, "Rat: bad rational literal");
    fmpq_canonicalise(v_);
  }
  Rat(const Rat &o) {
    fmpq_init(v_);
    fmpq_set(v_, o.v_);
  }
  Rat(Rat &&o) noexcept {
    fmpq_init(v_);
    fmpq_swap(v_, o.v_);
  }
  Rat &operator=(const Rat &o) {
    fmpq_set(v_, o.v_);
    return *this;
  }
  Rat &operator=(Rat &&o) noexcept {
    fmpq_swap(v_, o.v_);
    return *this;
  }
  Rat &operator=(long x) {
    fmpq_set_si(v_, x, 1);
    return *this;
  }
  ~Rat() { fmpq_clear(v_); }

  fmpq *raw() { return v_; }
  const fmpq *raw() const { return v_; }

  Rat &operator+=(const Rat &o) {
    fmpq_add(v_, v_, o.v_);
    return *this;
  }
  Rat &operator-=(const Rat &o) {
    fmpq_sub(v_, v_, o.v_);
    return *this;
  }
  Rat &operator*=(const Rat &o) {
    fmpq_mul(v_, v_, o.v_);
    return *this;
  }
  Rat &operator/=(const Rat &o) {
    fmpq_div(v_, v_, o.v_);
    return *this;
  }

  friend Rat operator+(Rat a, const Rat &b) { return a += b; }
  friend Rat operator-(Rat a, const Rat &b) { return a -= b; }
  friend Rat operator*(Rat a, const Rat &b) { return a *= b; }
  friend Rat operator/(Rat a, const Rat &b) { return a /= b; }
  friend Rat operator-(const Rat &a) {
    Rat r;
    fmpq_neg(r.v_, a.v_);
    return r;
  }

  friend bool operator==(const Rat &a, const Rat &b) {
    return fmpq_equal(a.v_, b.v_);
  }
  friend bool operator!=(const Rat &a, const Rat &b) { return !(a == b); }
  friend bool operator<(const Rat &a, const Rat &b) {
    return fmpq_cmp(a.v_, b.v_) < 0;
  }
  friend bool operator>(const Rat &a, const Rat &b) { return b < a; }
  friend bool operator<=(const Rat &a, const Rat &b) { return !(b < a); }
  friend bool operator>=(const Rat &a, const Rat &b) { return !(a < b); }

  Int get_num() const {
    Int r;
    fmpz_set(r.raw(), fmpq_numref(v_));
    return r;
  }
  Int get_den() const {
    Int r;
    fmpz_set(r.raw(), fmpq_denref(v_));
    return r;
  }
  std::string get_str() const {
    char *s = fmpq_get_str(nullptr, 10, v_);
    std::string r(s);
    flint_free(s);
    return r;
  }
  double get_d() const { return fmpq_get_d(v_); }

  friend std::ostream &operator<<(std::ostream &out, const Rat &a) {
    return out << a.get_str();
  }

private:
  fmpq_t v_;
};

// Scalar conversions between raw FLINT entries and the wrappers.
inline Int ToInt(const fmpz *f) {
  Int r;
  fmpz_set(r.raw(), f);
  return r;
}
inline Rat ToRat(const fmpq *q) {
  Rat r;
  fmpq_set(r.raw(), q);
  return r;
}
inline void SetFmpz(fmpz *f, const Int &v) { fmpz_set(f, v.raw()); }
inline void SetFmpq(fmpq *q, const Rat &v) { fmpq_set(q, v.raw()); }

// A fixed-length integer vector backed by a contiguous fmpz block.
class IntVec {
public:
  IntVec() = default;
  explicit IntVec(long n) : v_(_fmpz_vec_init(n)), n_(n) {} // zeros
  IntVec(long n, const Int &fill) : IntVec(n) {
    for (long i = 0; i < n_; ++i)
      SetFmpz(v_ + i, fill);
  }
  IntVec(long n, long fill) : IntVec(n) {
    for (long i = 0; i < n_; ++i)
      fmpz_set_si(v_ + i, fill);
  }
  IntVec(std::initializer_list<long> xs) : IntVec(long(xs.size())) {
    long i = 0;
    for (long x : xs)
      fmpz_set_si(v_ + i++, x);
  }
  IntVec(const IntVec &o) : IntVec(o.n_) { _fmpz_vec_set(v_, o.v_, n_); }
  IntVec(IntVec &&o) noexcept : v_(o.v_), n_(o.n_) {
    o.v_ = nullptr;
    o.n_ = 0;
  }
  IntVec &operator=(const IntVec &o) {
    if (this != &o) {
      IntVec tmp(o);
      Swap(tmp);
    }
    return *this;
  }
  IntVec &operator=(IntVec &&o) noexcept {
    Swap(o);
    return *this;
  }
  ~IntVec() {
    if (v_)
      _fmpz_vec_clear(v_, n_);
  }
  void Swap(IntVec &o) noexcept {
    std::swap(v_, o.v_);
    std::swap(n_, o.n_);
  }

  long size() const { return n_; }
  bool empty() const { return n_ == 0; }
  Int operator[](long i) const { return ToInt(v_ + i); }
  void Set(long i, const Int &v) { SetFmpz(v_ + i, v); }
  void Set(long i, long v) { fmpz_set_si(v_ + i, v); }
  fmpz *at(long i) { return v_ + i; }
  const fmpz *at(long i) const { return v_ + i; }
  fmpz *data() { return v_; }
  const fmpz *data() const { return v_; }
  bool IsZero() const { return _fmpz_vec_is_zero(v_, n_); }
  // In place: this += c * v (v must be the same length). No allocation.
  void AddScaled(const IntVec &v, const Int &c) {
    _fmpz_vec_scalar_addmul_fmpz(v_, v.v_, n_, c.raw());
  }
  // Sum of all entries.
  Int Sum() const {
    Int s;
    _fmpz_vec_sum(s.raw(), v_, n_);
    return s;
  }
  bool operator==(const IntVec &o) const {
    return n_ == o.n_ && _fmpz_vec_equal(v_, o.v_, n_);
  }
  bool operator!=(const IntVec &o) const { return !(*this == o); }

  // Debug rendering: "[a b c]" (empty vector prints "[]").
  friend std::ostream &operator<<(std::ostream &out, const IntVec &v) {
    out << '[';
    for (long i = 0; i < v.n_; ++i)
      out << (i ? " " : "") << v[i];
    return out << ']';
  }

private:
  fmpz *v_ = nullptr;
  long n_ = 0;
};

// A fixed-length rational vector backed by a contiguous fmpq block.
class RatVec {
public:
  RatVec() = default;
  explicit RatVec(long n) : v_(_fmpq_vec_init(n)), n_(n) {} // zeros
  RatVec(long n, const Rat &fill) : RatVec(n) {
    for (long i = 0; i < n_; ++i)
      SetFmpq(v_ + i, fill);
  }
  RatVec(std::initializer_list<long> xs) : RatVec(long(xs.size())) {
    long i = 0;
    for (long x : xs)
      fmpq_set_si(v_ + i++, x, 1);
  }
  RatVec(const RatVec &o) : RatVec(o.n_) {
    for (long i = 0; i < n_; ++i)
      fmpq_set(v_ + i, o.v_ + i);
  }
  RatVec(RatVec &&o) noexcept : v_(o.v_), n_(o.n_) {
    o.v_ = nullptr;
    o.n_ = 0;
  }
  RatVec &operator=(const RatVec &o) {
    if (this != &o) {
      RatVec tmp(o);
      Swap(tmp);
    }
    return *this;
  }
  RatVec &operator=(RatVec &&o) noexcept {
    Swap(o);
    return *this;
  }
  ~RatVec() {
    if (v_)
      _fmpq_vec_clear(v_, n_);
  }
  void Swap(RatVec &o) noexcept {
    std::swap(v_, o.v_);
    std::swap(n_, o.n_);
  }

  long size() const { return n_; }
  bool empty() const { return n_ == 0; }
  Rat operator[](long i) const { return ToRat(v_ + i); }
  void Set(long i, const Rat &v) { SetFmpq(v_ + i, v); }
  void Set(long i, long v) { fmpq_set_si(v_ + i, v, 1); }
  fmpq *at(long i) { return v_ + i; }
  const fmpq *at(long i) const { return v_ + i; }
  fmpq *data() { return v_; }
  const fmpq *data() const { return v_; }
  bool IsZero() const {
    for (long i = 0; i < n_; ++i)
      if (!fmpq_is_zero(v_ + i))
        return false;
    return true;
  }
  // In place: this += c * v (v must be the same length). No allocation.
  void AddScaled(const RatVec &v, const Rat &c) {
    for (long i = 0; i < n_; ++i)
      fmpq_addmul(v_ + i, v.v_ + i, c.raw());
  }
  bool operator==(const RatVec &o) const {
    if (n_ != o.n_)
      return false;
    for (long i = 0; i < n_; ++i)
      if (!fmpq_equal(v_ + i, o.v_ + i))
        return false;
    return true;
  }
  bool operator!=(const RatVec &o) const { return !(*this == o); }

  // Debug rendering: "[1 2/3 4]" (empty vector prints "[]").
  friend std::ostream &operator<<(std::ostream &out, const RatVec &v) {
    out << '[';
    for (long i = 0; i < v.n_; ++i)
      out << (i ? " " : "") << v[i];
    return out << ']';
  }

private:
  fmpq *v_ = nullptr;
  long n_ = 0;
};

// A row-major integer matrix owning an fmpz_mat_t.
class IntMat {
public:
  IntMat() { fmpz_mat_init(m_, 0, 0); }
  IntMat(long r, long c) { fmpz_mat_init(m_, r, c); } // zeros
  IntMat(std::initializer_list<std::initializer_list<long>> rows)
      : IntMat(long(rows.size()),
               rows.size() ? long(rows.begin()->size()) : 0) {
    long i = 0;
    for (const auto &row : rows) {
      long j = 0;
      for (long x : row)
        fmpz_set_si(fmpz_mat_entry(m_, i, j++), x);
      ++i;
    }
  }
  static IntMat FromRows(const std::vector<IntVec> &rows) {
    IntMat m(long(rows.size()), rows.empty() ? 0 : rows[0].size());
    for (long i = 0; i < m.Rows(); ++i)
      _fmpz_vec_set(m.RowPtr(i), rows[i].data(), m.Cols());
    return m;
  }
  static IntMat Identity(long n) {
    IntMat m(n, n);
    fmpz_mat_one(m.m_);
    return m;
  }
  IntMat(const IntMat &o) { fmpz_mat_init_set(m_, o.m_); }
  IntMat(IntMat &&o) noexcept {
    fmpz_mat_init(m_, 0, 0);
    fmpz_mat_swap(m_, o.m_);
  }
  IntMat &operator=(const IntMat &o) {
    if (this != &o) {
      IntMat tmp(o);
      fmpz_mat_swap(m_, tmp.m_);
    }
    return *this;
  }
  IntMat &operator=(IntMat &&o) noexcept {
    fmpz_mat_swap(m_, o.m_);
    return *this;
  }
  ~IntMat() { fmpz_mat_clear(m_); }

  long Rows() const { return fmpz_mat_nrows(m_); }
  long Cols() const { return fmpz_mat_ncols(m_); }
  bool Empty() const { return Rows() == 0; }
  Int operator()(long i, long j) const {
    return ToInt(fmpz_mat_entry(m_, i, j));
  }
  void Set(long i, long j, const Int &v) {
    SetFmpz(fmpz_mat_entry(m_, i, j), v);
  }
  void Set(long i, long j, long v) { fmpz_set_si(fmpz_mat_entry(m_, i, j), v); }
  fmpz *Entry(long i, long j) { return fmpz_mat_entry(m_, i, j); }
  const fmpz *Entry(long i, long j) const { return fmpz_mat_entry(m_, i, j); }
  fmpz *RowPtr(long i) { return fmpz_mat_row(m_, i); }
  const fmpz *RowPtr(long i) const { return fmpz_mat_row(m_, i); }
  IntVec RowVec(long i) const {
    IntVec v(Cols());
    _fmpz_vec_set(v.data(), RowPtr(i), Cols());
    return v;
  }
  void SetRow(long i, const IntVec &v) {
    _fmpz_vec_set(RowPtr(i), v.data(), Cols());
  }
  bool IsZeroRow(long i) const { return fmpz_mat_is_zero_row(m_, i); }
  bool operator==(const IntMat &o) const { return fmpz_mat_equal(m_, o.m_); }
  bool operator!=(const IntMat &o) const { return !(*this == o); }

  // Debug rendering: one bracketed row per line, e.g.
  //   [[1 2 3]
  //    [4 5 6]]
  // (empty matrix prints "[]").
  friend std::ostream &operator<<(std::ostream &out, const IntMat &m) {
    out << '[';
    for (long i = 0; i < m.Rows(); ++i) {
      if (i)
        out << "\n ";
      out << '[';
      for (long j = 0; j < m.Cols(); ++j)
        out << (j ? " " : "") << m(i, j);
      out << ']';
    }
    return out << ']';
  }

  fmpz_mat_struct *raw() { return m_; }
  const fmpz_mat_struct *raw() const { return m_; }

private:
  fmpz_mat_t m_;
};

// A row-major rational matrix owning an fmpq_mat_t.
class RatMat {
public:
  RatMat() { fmpq_mat_init(m_, 0, 0); }
  RatMat(long r, long c) { fmpq_mat_init(m_, r, c); } // zeros
  // Entrywise promotion of an integer matrix to rationals.
  explicit RatMat(const IntMat &a) {
    fmpq_mat_init(m_, a.Rows(), a.Cols());
    fmpq_mat_set_fmpz_mat(m_, a.raw());
  }
  RatMat(const RatMat &o) {
    fmpq_mat_init(m_, o.Rows(), o.Cols());
    fmpq_mat_set(m_, o.m_);
  }
  RatMat(RatMat &&o) noexcept {
    fmpq_mat_init(m_, 0, 0);
    fmpq_mat_swap(m_, o.m_);
  }
  RatMat &operator=(const RatMat &o) {
    if (this != &o) {
      RatMat tmp(o);
      fmpq_mat_swap(m_, tmp.m_);
    }
    return *this;
  }
  RatMat &operator=(RatMat &&o) noexcept {
    fmpq_mat_swap(m_, o.m_);
    return *this;
  }
  ~RatMat() { fmpq_mat_clear(m_); }

  long Rows() const { return fmpq_mat_nrows(m_); }
  long Cols() const { return fmpq_mat_ncols(m_); }
  bool Empty() const { return Rows() == 0; }
  Rat operator()(long i, long j) const {
    return ToRat(fmpq_mat_entry(m_, i, j));
  }
  void Set(long i, long j, const Rat &v) {
    SetFmpq(fmpq_mat_entry(m_, i, j), v);
  }
  void Set(long i, long j, long v) {
    fmpq_set_si(fmpq_mat_entry(m_, i, j), v, 1);
  }
  fmpq *Entry(long i, long j) { return fmpq_mat_entry(m_, i, j); }
  const fmpq *Entry(long i, long j) const { return fmpq_mat_entry(m_, i, j); }
  bool operator==(const RatMat &o) const { return fmpq_mat_equal(m_, o.m_); }
  bool operator!=(const RatMat &o) const { return !(*this == o); }

  // Debug rendering: one bracketed row per line, e.g.
  //   [[1 2/3 4]
  //    [5 6 7/2]]
  // (empty matrix prints "[]").
  friend std::ostream &operator<<(std::ostream &out, const RatMat &m) {
    out << '[';
    for (long i = 0; i < m.Rows(); ++i) {
      if (i)
        out << "\n ";
      out << '[';
      for (long j = 0; j < m.Cols(); ++j)
        out << (j ? " " : "") << m(i, j);
      out << ']';
    }
    return out << ']';
  }

  fmpq_mat_struct *raw() { return m_; }
  const fmpq_mat_struct *raw() const { return m_; }

private:
  fmpq_mat_t m_;
};

// Entrywise integer -> rational vector.
inline RatVec ToRatVec(const IntVec &v) {
  RatVec r(v.size());
  for (long i = 0; i < v.size(); ++i)
    fmpq_set_fmpz(r.at(i), v.at(i));
  return r;
}

// base^exp for a non-negative integer exponent.
Int IPow(const Int &base, unsigned long exp);
// base^exp for a possibly negative integer exponent (base != 0).
Rat RPow(const Rat &base, long exp);

// A rational y > 0 with y*y >= x, for x >= 0: a certified upper bound on
// sqrt(x). Lets a search prune on a bound containing square roots without
// letting a double decide anything (the bound is only ever used in the safe
// direction). y*y > x strictly unless x == 0. Tight in the ABSOLUTE sense:
// y <= sqrt(x) + 2^-31, so the relative slack grows as x -> 0.
Rat SqrtUpper(const Rat &x);

// Standard Euclidean dot product / squared norm (exact, _fmpz_vec_dot).
Int Dot(const IntVec &a, const IntVec &b);
Int Norm2(const IntVec &a);
// Row-pointer variant for matrix rows (length n each).
Int Dot(const fmpz *a, const fmpz *b, long n);
Rat Dot(const RatVec &a, const RatVec &b);

// A strictly-positive rational held in fully-factored form: prod_p p^e(p) with
// p prime and e(p) a (possibly negative) integer. This is how the paper writes
// center densities (7^10 / 2^31, 35^23.5 / (2^70 3^24), ...); keeping the
// factorization lets us both compare exactly and render in the paper's style,
// including the half-integer exponents that appear when displaying delta as the
// square root of the exact rational delta^2.
class Factored {
public:
  Factored() = default; // represents 1

  // Factor a positive integer / rational over small primes. Aborts (CHECK) if a
  // prime factor exceeds the trial-division bound, which never happens for the
  // small primes (2,3,5,7,11,13,17) occurring in this construction.
  static Factored FromInt(const Int &n);
  static Factored FromRat(const Rat &r);
  static Factored PrimePower(long p, long exp);

  Factored &operator*=(const Factored &o);
  Factored &operator/=(const Factored &o);
  Factored Pow(long k) const;

  Rat ToRat() const;
  double ToDouble() const;

  // Exact equality of the represented rational.
  bool operator==(const Factored &o) const { return e_ == o.e_; }
  bool operator!=(const Factored &o) const { return e_ != o.e_; }

  // "7^10 / 2^31" style. ToStringSqrt renders the square root, i.e. halves
  // every exponent, using a ".5" suffix for odd exponents (as in "3^10.5").
  std::string ToString() const;
  std::string ToStringSqrt() const;

  const std::map<long, long> &exponents() const { return e_; }

private:
  std::map<long, long> e_; // prime -> exponent; entries with exponent 0 removed
};

} // namespace antipode::base

// The vocabulary types are re-exported into the root namespace. Every layer
// (base, linalg, lattices, core, search, cli) is a namespace nested inside
// `antipode`, so an unqualified `IntMat` anywhere in the tree resolves here by
// ordinary enclosing-namespace lookup -- which is why 2,000-odd signatures and
// locals need no `` prefix. Their true names remain antipode::*.
//
// This is the ONLY thing at root scope; everything else belongs to a layer.
// Keep it that way: root scope is the vocabulary and nothing else.
//
// The free functions (Dot, Norm2, IPow, RPow, SqrtUpper, ToRat, ToRatVec, abs)
// are deliberately NOT re-exported -- each takes a vocabulary type, so ADL
// already finds them in antipode::base from any nested namespace, and hoisting
// `abs` to root scope next to std::abs invites trouble.
namespace antipode {
using base::Factored;
using base::Int;
using base::IntMat;
using base::IntVec;
using base::Rat;
using base::RatMat;
using base::RatVec;
} // namespace antipode
