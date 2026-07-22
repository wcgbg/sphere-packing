#include "antipode/linalg/lattice_ops.h"

#include "antipode/linalg/linalg.h"

#include "fplll/fplll.h"
#include "absl/log/check.h"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <utility>
#include <vector>

namespace antipode {

namespace {

fplll::ZZ_mat<mpz_t> ToFplll(const IntMat &B) {
  const long r = B.Rows();
  const long n = B.Cols();
  fplll::ZZ_mat<mpz_t> b(r, n);
  for (long i = 0; i < r; ++i)
    for (long j = 0; j < n; ++j)
      // fplll boundary: copy the fmpz entry into fplll's mpz_t.
      fmpz_get_mpz(b[i][j].get_data(), B.Entry(i, j));
  return b;
}

IntMat FromFplll(fplll::ZZ_mat<mpz_t> &b) {
  IntMat out(b.get_rows(), b.get_cols());
  for (long i = 0; i < out.Rows(); ++i)
    for (long j = 0; j < out.Cols(); ++j)
      // fplll boundary: copy fplll's mpz_t back into the fmpz entry.
      fmpz_set_mpz(out.Entry(i, j), b[i][j].get_data());
  return out;
}

} // namespace

IntMat LLLReduce(const IntMat &B) {
  if (B.Rows() == 0)
    return {};
  fplll::ZZ_mat<mpz_t> b = ToFplll(B);
  int status = fplll::lll_reduction(b, fplll::LLL_DEF_DELTA, fplll::LLL_DEF_ETA,
                                    fplll::LM_WRAPPER);
  CHECK_EQ(status, fplll::RED_SUCCESS)
      << "LLL failed: " << fplll::get_red_status_str(status);
  return FromFplll(b);
}

// BKZ-reduce (via fplll) for a much flatter Gram-Schmidt profile than LLL,
// which keeps the enumeration tree small in high dimensions (e.g. finding P48's
// norm-4 vector quickly). Falls back to plain LLL for small lattices.
IntMat StrongReduce(const IntMat &B) {
  IntMat bred = LLLReduce(B);
  const long r = bred.Rows();
  if (r < 32)
    return bred; // LLL is plenty below ~32 dimensions
  fplll::ZZ_mat<mpz_t> b = ToFplll(bred);
  int block = static_cast<int>(std::min<long>(r, 40));
  int status = fplll::bkz_reduction(b, block, fplll::BKZ_DEFAULT);
  CHECK_EQ(status, fplll::RED_SUCCESS)
      << "BKZ failed: " << fplll::get_red_status_str(status);
  return FromFplll(b);
}

namespace {

// Rational LDL^T decomposition of a symmetric positive-definite integer Gram
// matrix G: returns q with q(i,i) = D_i > 0 and q(i,j) = U_ij (i<j) such that
//   x^T G x = sum_i D_i (x_i + sum_{j>i} U_ij x_j)^2.
RatMat CholeskyLDL(const IntMat &G) {
  const long r = G.Rows();
  RatMat q(r, r);
  Rat t; // reused scratch; the accumulation stays in-place in q's storage
  for (long i = 0; i < r; ++i) {
    fmpq *dii = q.Entry(i, i);
    fmpq_set_fmpz(dii, G.Entry(i, i)); // dii = G(i,i)
    for (long k = 0; k < i; ++k) {
      // dii -= q(k,k) * q(k,i)^2
      fmpq_mul(t.raw(), q.Entry(k, i), q.Entry(k, i)); // t = q(k,i)^2
      fmpq_mul(t.raw(), t.raw(), q.Entry(k, k));       // t *= q(k,k)
      fmpq_sub(dii, dii, t.raw());                     // dii -= t
    }
    CHECK(fmpq_sgn(dii) > 0) // dii = D_i must be > 0
        << "CholeskyLDL: non-positive pivot (basis not full rank?)";
    for (long j = i + 1; j < r; ++j) {
      fmpq *qij = q.Entry(i, j);
      fmpq_set_fmpz(qij, G.Entry(i, j)); // qij = G(i,j)
      for (long k = 0; k < i; ++k) {
        // qij -= q(k,k) * q(k,i) * q(k,j)
        fmpq_mul(t.raw(), q.Entry(k, i), q.Entry(k, j)); // t = q(k,i)*q(k,j)
        fmpq_mul(t.raw(), t.raw(), q.Entry(k, k));       // t *= q(k,k)
        fmpq_sub(qij, qij, t.raw());                     // qij -= t
      }
      fmpq_div(qij, qij, dii); // qij = U_ij = qij / D_i
    }
  }
  return q;
}

// Recursive Fincke-Pohst navigated in double precision with a safety margin on
// the radius: emit every integer coefficient vector x whose double-evaluated
// Q(x) = sum_i d[i][i] (x_i + sum_{j>i} d[i][j] x_j)^2 <= radius_margin. Every
// emitted vector is exactly rechecked by the caller, and the margin (far larger
// than the accumulated float error) guarantees no exact solution is pruned; the
// known kissing numbers cross-check that the navigation misses nothing.
// Exact test applied to a leaf before it is collected. With `gram` unset every
// leaf is kept (the float navigation's job) and the caller rechecks exactly.
// With it set, only coefficient vectors x with
//
//   x^T G x + 2 x.linear + constant == *exact_norm2
//
// -- and, if primitive_only, with coprime coordinates -- are collected, which
// lets the enumeration stop at the first hit instead of materializing the whole
// ball. `linear`/`constant` describe a coset x -> w0 + x*B0 (see
// EnumerateFiberVectors); with both absent this is the plain norm x^T G x.
struct LeafFilter {
  const IntMat *gram = nullptr;
  const Int *exact_norm2 = nullptr;
  const IntVec *linear = nullptr; // linear_i = <B0_i, w0>
  const Int *constant = nullptr;  // |w0|^2
  bool primitive_only = false;
  bool allow_zero = false; // a coset's zero coefficient vector is a real point
};

struct EnumState {
  const std::vector<double> &dd; // flattened LDL factors
  int r = 0;
  size_t limit = 0;     // stop after this many candidate vectors (0 = no limit)
  long node_budget = 0; // remaining nodes before giving up (< 0 = unlimited)
  std::vector<long> x;
  std::vector<std::vector<long>> out;
  bool budget_exhausted = false;
  LeafFilter filter;
  // Rational center offset: the recursion navigates z = x + shift, i.e. it
  // enumerates the coset shift + Z^r inside the ellipsoid. Empty = origin.
  std::vector<double> shift;
  // Streaming mode: when set, accepted leaves are handed to *visit instead of
  // being collected into `out`; a false return stops the whole enumeration
  // (recorded in `stopped`).
  const std::function<bool(const std::vector<long> &)> *visit = nullptr;
  bool stopped = false;
  // The float search radius (margin included). Mutable mid-search: a
  // minimizing visitor may shrink it to the exact incumbent rounded
  // outward, so sibling subtrees prune against the improved bound.
  double dyn_budget = 0.0;
};

// Coefficients w.r.t. a basis change by a unimodular matrix, so their gcd is a
// property of the lattice vector: gcd == 1 iff the vector is primitive.
bool Coprime(const std::vector<long> &x) {
  long g = 0;
  for (long c : x)
    g = std::gcd(g, c);
  return g == 1;
}

// Does the leaf x pass the caller's exact filter?
bool AcceptLeaf(const EnumState &st) {
  if (st.filter.gram == nullptr)
    return true;
  if (st.filter.primitive_only && !Coprime(st.x))
    return false;
  IntVec y(st.r);
  for (int i = 0; i < st.r; ++i)
    y.Set(i, st.x[i]);
  Int f = QuadForm(*st.filter.gram, y);
  if (st.filter.linear != nullptr) {
    // f += 2 * <x, linear> + constant
    f += Int(2) * Dot(y, *st.filter.linear);
    f += *st.filter.constant;
  }
  return f == *st.filter.exact_norm2;
}

// Fincke-Pohst with Schnorr-Euchner center-out ordering (short vectors surface
// early) and an optional node budget. `used` is the float weight already
// committed by levels above i; the remaining budget at this level is
// st->dyn_budget - used, re-read on every test so a visitor that shrinks
// dyn_budget mid-search tightens all pruning from that point on.
void EnumRec(EnumState *st, int i, double used) {
  if (st->stopped)
    return;
  if (st->limit && st->out.size() >= st->limit)
    return;
  if (st->node_budget == 0) {
    st->budget_exhausted = true;
    return;
  }
  if (st->node_budget > 0)
    --st->node_budget;

  const int r = st->r;
  const bool shifted = !st->shift.empty();
  // T_i = sum_{j>i} d[i][j] * z_j, with z_j = x_j (+ shift_j).
  double t = 0.0;
  for (int j = i + 1; j < r; ++j) {
    const double zj = shifted ? st->x[j] + st->shift[j] : st->x[j];
    if (zj != 0.0)
      t += st->dd[i * r + j] * zj;
  }
  if (shifted)
    t += st->shift[i]; // fold shift_i in: the term is d_ii (x_i + t)^2

  double dii = st->dd[i * r + i];
  double bound = (st->dyn_budget - used) / dii; // (x_i + t)^2 <= bound
  double half = std::sqrt(std::max(0.0, bound)) + 1.0;
  long lo = static_cast<long>(std::floor(-t - half)) - 1;
  long hi = static_cast<long>(std::ceil(-t + half)) + 1;
  long center = static_cast<long>(std::floor(-t + 0.5));

  // Visit xi from the center outward: center, center-1, center+1, ...
  for (long step = 0;; ++step) {
    long xi = (step % 2 == 0) ? center + step / 2 : center - (step + 1) / 2;
    if (xi < lo || xi > hi) {
      // Once both directions leave the window, stop.
      if (center - (step + 1) / 2 < lo && center + step / 2 > hi)
        break;
      continue;
    }
    double dv = xi + t;
    double term = dii * dv * dv;
    if (used + term > st->dyn_budget)
      continue;
    st->x[i] = xi;
    if (i == 0) {
      bool nonzero = st->filter.allow_zero;
      for (long c : st->x)
        if (c != 0) {
          nonzero = true;
          break;
        }
      if (nonzero && AcceptLeaf(*st)) {
        if (st->visit != nullptr) {
          if (!(*st->visit)(st->x))
            st->stopped = true;
        } else {
          st->out.push_back(st->x);
        }
      }
    } else {
      EnumRec(st, i - 1, used + term);
    }
    if (st->stopped)
      break;
    if (st->limit && st->out.size() >= st->limit)
      break;
    if (st->node_budget == 0)
      break;
  }
  st->x[i] = 0;
}

bool LexPositive(const IntVec &v) {
  for (long i = 0; i < v.size(); ++i) {
    int s = fmpz_sgn(v.at(i)); // sign of v_i
    if (s != 0)
      return s > 0;
  }
  return false;
}

// v += c * row (row of bred, length n).
void AddMulRow(IntVec *v, const IntMat &bred, long i, long c) {
  if (c != 0)
    // v += c * bred_row_i
    _fmpz_vec_scalar_addmul_si(v->data(), bred.RowPtr(i), bred.Cols(), c);
}

// Core enumeration over the coset `shift` + Z^r under the form G: candidate
// integer coefficient vectors x with Q(x + shift) <= radius_d (float navigation
// + margin; the exact recheck is the LeafFilter's or the caller's job). An
// empty shift enumerates the lattice itself. budget_exhausted reports whether a
// node budget stopped the search early.
std::vector<std::vector<long>>
EnumerateCoeffsCore(const IntMat &G, double radius_d, size_t limit,
                    long node_budget, bool *budget_exhausted, LeafFilter filter,
                    std::vector<double> shift) {
  const long r = G.Rows();
  RatMat q = CholeskyLDL(G);
  std::vector<double> dd(r * r);
  for (long i = 0; i < r; ++i)
    for (long j = 0; j < r; ++j)
      dd[i * r + j] =
          fmpq_get_d(q.Entry(i, j)); // double copy of the LDL factor
  double margin = std::abs(radius_d) * 1e-9 + 1e-6;

  EnumState st{dd,
               static_cast<int>(r),
               limit,
               node_budget,
               std::vector<long>(r, 0),
               {},
               false,
               filter,
               std::move(shift)};
  st.dyn_budget = radius_d + margin;
  EnumRec(&st, static_cast<int>(r) - 1, /*used=*/0.0);
  if (budget_exhausted)
    *budget_exhausted = st.budget_exhausted;
  return std::move(st.out);
}

// Candidate integer coefficient vectors y with y^T G y <= radius2.
std::vector<std::vector<long>>
EnumerateCoeffsGram(const IntMat &G, const Int &radius2, size_t limit,
                    long node_budget, bool *budget_exhausted,
                    LeafFilter filter = {}) {
  return EnumerateCoeffsCore(G, radius2.get_d(), limit, node_budget,
                             budget_exhausted, filter, {});
}

// Streaming core: candidate coefficient vectors go to `visit` one at a time
// (float navigation; the exact recheck is the visitor's job). Returns true
// iff the tree was fully explored, i.e. visit never returned false.
bool VisitCoeffsGram(
    const IntMat &G, double radius_d,
    const std::function<bool(const std::vector<long> &)> &visit) {
  const long r = G.Rows();
  RatMat q = CholeskyLDL(G);
  std::vector<double> dd(r * r);
  for (long i = 0; i < r; ++i)
    for (long j = 0; j < r; ++j)
      dd[i * r + j] =
          fmpq_get_d(q.Entry(i, j)); // double copy of the LDL factor
  double margin = std::abs(radius_d) * 1e-9 + 1e-6;

  EnumState st{dd,
               static_cast<int>(r),
               /*limit=*/0,
               /*node_budget=*/-1,
               std::vector<long>(r, 0),
               {},
               false,
               LeafFilter{},
               {}};
  st.visit = &visit;
  st.dyn_budget = radius_d + margin;
  EnumRec(&st, static_cast<int>(r) - 1, /*used=*/0.0);
  return !st.stopped;
}

} // namespace

// Core enumeration returning candidate coefficient vectors (exact recheck is
// the caller's job). budget_exhausted reports whether a node budget stopped it
// early.
std::vector<std::vector<long>> EnumerateCoeffs(const IntMat &bred,
                                               const Int &radius2, size_t limit,
                                               long node_budget,
                                               bool *budget_exhausted) {
  return EnumerateCoeffsGram(Gram(bred), radius2, limit, node_budget,
                             budget_exhausted);
}

std::vector<IntVec> EnumerateGramVectors(const IntMat &G, const Int &radius2,
                                         bool one_per_pair, size_t limit,
                                         long node_budget,
                                         bool *budget_exhausted) {
  const long k = G.Rows();
  if (k == 0)
    return {};
  std::vector<std::vector<long>> coeffs =
      EnumerateCoeffsGram(G, radius2, limit, node_budget, budget_exhausted);
  std::vector<IntVec> out;
  out.reserve(coeffs.size());
  for (const std::vector<long> &c : coeffs) {
    IntVec y(k);
    for (long i = 0; i < k; ++i)
      y.Set(i, c[i]);
    if (QuadForm(G, y) > radius2)
      continue; // exact recheck filters the float margin
    if (one_per_pair && !LexPositive(y))
      continue;
    out.push_back(std::move(y));
  }
  return out;
}

bool VisitShortVectors(const IntMat &B, const Int &radius2, bool one_per_pair,
                       const std::function<bool(const IntVec &)> &visit) {
  if (B.Rows() == 0)
    return true;
  IntMat bred = StrongReduce(B);
  const long n = bred.Cols();
  const long r = bred.Rows();
  return VisitCoeffsGram(
      Gram(bred), radius2.get_d(), [&](const std::vector<long> &c) {
        IntVec v(n);
        for (long i = 0; i < r; ++i)
          AddMulRow(&v, bred, i, c[i]);
        if (Norm2(v) > radius2)
          return true; // float-margin candidate; skip, keep enumerating
        if (one_per_pair && !LexPositive(v))
          return true;
        return visit(v);
      });
}

std::vector<IntVec> EnumerateShortVectors(const IntMat &B, const Int &radius2,
                                          bool one_per_pair, size_t limit) {
  std::vector<IntVec> out;
  VisitShortVectors(B, radius2, one_per_pair, [&](const IntVec &v) {
    out.push_back(v);
    return limit == 0 || out.size() < limit;
  });
  return out;
}

bool HasShortVector(const IntMat &B, const Int &radius2, bool already_reduced) {
  if (B.Rows() == 0)
    return false;
  IntMat bred = already_reduced ? B : StrongReduce(B);
  const long n = bred.Cols();
  const long r = bred.Rows();
  std::vector<std::vector<long>> coeffs =
      EnumerateCoeffs(bred, radius2, /*limit=*/1, /*node_budget=*/-1, nullptr);
  for (const std::vector<long> &c : coeffs) {
    IntVec v(n);
    for (long i = 0; i < r; ++i)
      AddMulRow(&v, bred, i, c[i]);
    if (Norm2(v) <= radius2)
      return true;
  }
  return false;
}

ShortVectorProbe ProbeShortVector(const IntMat &B, const Int &radius2,
                                  long node_budget, bool already_reduced) {
  if (B.Rows() == 0)
    return {false, false};
  IntMat bred = already_reduced ? B : StrongReduce(B);
  const long n = bred.Cols();
  const long r = bred.Rows();
  bool exhausted = false;
  std::vector<std::vector<long>> coeffs =
      EnumerateCoeffs(bred, radius2, /*limit=*/1, node_budget, &exhausted);
  for (const std::vector<long> &c : coeffs) {
    IntVec v(n);
    for (long i = 0; i < r; ++i)
      AddMulRow(&v, bred, i, c[i]);
    if (Norm2(v) <= radius2)
      return {true, exhausted};
  }
  return {false, exhausted};
}

IntVec FindPrimitiveVectorOfNorm2(const IntMat &B, const Int &norm2,
                                  long node_budget, bool *budget_exhausted,
                                  bool already_reduced) {
  CHECK(B.Rows() > 0);
  if (budget_exhausted)
    *budget_exhausted = false;
  IntMat bred = already_reduced ? B : StrongReduce(B);
  const long n = bred.Cols();
  const long r = bred.Rows();
  const IntMat G = Gram(bred);

  // The filter accepts only leaves of exact norm norm2 with coprime
  // coefficients, so limit = 1 stops the search at the first primitive hit.
  LeafFilter filter;
  filter.gram = &G;
  filter.exact_norm2 = &norm2;
  filter.primitive_only = true;
  bool exhausted = false;
  std::vector<std::vector<long>> coeffs = EnumerateCoeffsGram(
      G, norm2, /*limit=*/1, node_budget, &exhausted, filter);
  if (budget_exhausted)
    *budget_exhausted = exhausted;
  if (coeffs.empty())
    return {};

  IntVec v(n);
  for (long i = 0; i < r; ++i)
    AddMulRow(&v, bred, i, coeffs[0][i]);
  CHECK_EQ(Norm2(v), norm2) << "FindPrimitiveVectorOfNorm2: norm mismatch";
  return v;
}

std::vector<IntVec> EnumerateFiberVectors(const IntMat &B, const IntVec &v,
                                          const Int &ip, const Int &norm2,
                                          size_t limit, long node_budget,
                                          bool *budget_exhausted) {
  const long n = B.Cols();
  if (budget_exhausted)
    *budget_exhausted = false;

  // A particular w0 in Lambda with <v, w0> == ip. The row-span of the column
  // (<B_i, v>)_i is <Lambda, v>, so this succeeds exactly when ip is
  // attainable.
  IntMat a(B.Rows(), 1);
  for (long i = 0; i < B.Rows(); ++i)
    a.Set(i, 0, Dot(B.RowPtr(i), v.data(), n));
  IntVec rhs(1);
  rhs.Set(0, ip);
  IntVec coeff;
  if (!SolveIntegerLinear(a, rhs, &coeff))
    return {}; // ip is not an attainable inner product
  IntVec w0(n);
  for (long i = 0; i < B.Rows(); ++i)
    AddMulRow(&w0, B, i, coeff[i].get_si());
  CHECK_EQ(Dot(v, w0), ip);

  // The fiber is w0 + (Lambda cap v^perp): enumerate x with
  //   |w0 + x*B0|^2 = x^T G0 x + 2 x.u + |w0|^2 == norm2.
  const IntMat b0 = StrongReduce(IntersectOrthogonal(B, IntMat::FromRows({v})));
  if (b0.Rows() == 0)
    return Norm2(w0) == norm2 ? std::vector<IntVec>{w0} : std::vector<IntVec>{};
  const long r = b0.Rows();
  const IntMat g0 = Gram(b0);
  IntVec u(r);
  for (long i = 0; i < r; ++i)
    u.Set(i, Dot(b0.RowPtr(i), w0.data(), n));
  const Int k = Norm2(w0);

  // Complete the square: |w0 + x*B0|^2 = Q(x + t) + k - t^T G0 t, t = G0^{-1}
  // u. Navigation runs on the coset x + t; acceptance stays exact via the
  // filter.
  const RatMat g0_inv = InverseRat(g0);
  std::vector<double> shift(r);
  Rat tgt; // t^T G0 t = u^T G0^{-1} u
  for (long i = 0; i < r; ++i) {
    Rat ti;
    for (long j = 0; j < r; ++j)
      ti += ToRat(g0_inv.Entry(i, j)) * Rat(u[j]); // t_i = sum_j (G0^-1)_ij u_j
    tgt += ti * Rat(u[i]);                         // t^T G0 t = sum_i t_i u_i
    shift[i] = ti.get_d();
  }
  const Rat radius = Rat(norm2) - Rat(k) + tgt;
  if (radius < 0)
    return {}; // the coset does not meet the ball at all

  LeafFilter filter;
  filter.gram = &g0;
  filter.exact_norm2 = &norm2;
  filter.linear = &u;
  filter.constant = &k;
  filter.allow_zero = true; // x = 0 means w = w0, a genuine fiber point
  bool exhausted = false;
  const std::vector<std::vector<long>> coeffs = EnumerateCoeffsCore(
      g0, radius.get_d(), limit, node_budget, &exhausted, filter, shift);
  if (budget_exhausted)
    *budget_exhausted = exhausted;

  std::vector<IntVec> out;
  out.reserve(coeffs.size());
  for (const std::vector<long> &c : coeffs) {
    IntVec w = w0;
    for (long i = 0; i < r; ++i)
      AddMulRow(&w, b0, i, c[i]);
    CHECK_EQ(Norm2(w), norm2) << "EnumerateFiberVectors: norm mismatch";
    CHECK_EQ(Dot(v, w), ip) << "EnumerateFiberVectors: inner product mismatch";
    out.push_back(std::move(w));
  }
  return out;
}

IntMat ReduceGramWithTransform(const IntMat &G, IntMat *transform) {
  const long r = G.Rows();
  CHECK(r > 0);
  CHECK_EQ(G.Cols(), r);

  // Floating Cholesky G = C C^T (row vectors of lower-triangular C), scaled by
  // 2^kShift and rounded: an integer proxy basis whose Gram is within ~2^-25
  // relative of 2^(2 kShift) G. Only reduction quality depends on this.
  constexpr double kShift = 33554432.0; // 2^25
  std::vector<double> c(r * r, 0.0);
  for (long i = 0; i < r; ++i)
    for (long j = 0; j <= i; ++j) {
      double s = G(i, j).get_d();
      for (long k = 0; k < j; ++k)
        s -= c[i * r + k] * c[j * r + k];
      if (i == j) {
        CHECK(s > 0) << "ReduceGramWithTransform: Gram not positive definite";
        c[i * r + i] = std::sqrt(s);
      } else {
        c[i * r + j] = s / c[j * r + j];
      }
    }
  IntMat proxy(r, r);
  for (long i = 0; i < r; ++i)
    for (long j = 0; j <= i; ++j) {
      const double scaled = c[i * r + j] * kShift;
      CHECK_LT(std::abs(scaled), 4.0e18) // llround must stay in int64
          << "ReduceGramWithTransform: Gram entries too large for the proxy";
      proxy.Set(i, j, std::llround(scaled));
    }

  // U is exact: StrongReduce permutes/combines the proxy's integer rows, so
  // the coefficients of the reduced rows in the proxy rows are integers, and
  // the two bases span the same lattice, so |det U| = 1.
  const IntMat reduced = StrongReduce(proxy);
  IntMat u = SolveIntegerCombination(proxy, reduced);
  CHECK(abs(Det(u)) == Int(1))
      << "ReduceGramWithTransform: transform not unimodular";

  IntMat ug(r, r);
  fmpz_mat_mul(ug.raw(), u.raw(), G.raw()); // ug = U * G
  IntMat ut(r, r);
  fmpz_mat_transpose(ut.raw(), u.raw()); // ut = U^T
  IntMat out(r, r);
  fmpz_mat_mul(out.raw(), ug.raw(), ut.raw()); // out = U * G * U^T
  if (transform != nullptr)
    *transform = std::move(u);
  return out;
}

Int ShortestNorm2(const IntMat &B) {
  CHECK(B.Rows() > 0);
  IntMat bred = StrongReduce(B);
  const long r = bred.Rows();
  const long n = bred.Cols();
  fplll::ZZ_mat<mpz_t> b = ToFplll(bred);

  std::vector<fplll::Z_NR<mpz_t>> sol;
  int status =
      fplll::shortest_vector(b, sol, fplll::SVPM_PROVED, fplll::SVP_DEFAULT);
  CHECK_EQ(status, fplll::RED_SUCCESS)
      << "SVP failed: " << fplll::get_red_status_str(status);

  // Reconstruct the shortest vector exactly and return its exact squared norm.
  // fmpz_set_mpz crosses the fplll (mpz_t) boundary; the coefficient is an Int.
  IntVec v(n);
  Int c;
  for (long i = 0; i < r; ++i) {
    fmpz_set_mpz(c.raw(),
                 sol[i].get_data()); // c = i-th solution coeff (from fplll)
    if (!fmpz_is_zero(c.raw()))
      // v += c * bred_row_i  (v = sum_i c_i * basis_i)
      _fmpz_vec_scalar_addmul_fmpz(v.data(), bred.RowPtr(i), n, c.raw());
  }
  return Norm2(v);
}

Int MinNorm2(const IntMat &B) {
  CHECK(B.Rows() > 0) << "MinNorm2: empty lattice";
  IntMat bred = LLLReduce(B);
  // A basis vector norm is an upper bound for the minimum; enumerate up to it.
  Int radius2 = Dot(bred.RowPtr(0), bred.RowPtr(0), bred.Cols());
  for (long i = 1; i < bred.Rows(); ++i)
    radius2 =
        std::min(radius2, Dot(bred.RowPtr(i), bred.RowPtr(i), bred.Cols()));
  std::vector<IntVec> vs = EnumerateShortVectors(bred, radius2, true);
  CHECK(!vs.empty());
  Int m = Norm2(vs[0]);
  for (const IntVec &v : vs)
    m = std::min(m, Norm2(v));
  return m;
}

} // namespace antipode
