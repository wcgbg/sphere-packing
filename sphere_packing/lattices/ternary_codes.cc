#include "sphere_packing/lattices/ternary_codes.h"

#include "absl/log/check.h"

#include <cstdint>
#include <optional>
#include <vector>

namespace antipode::lattices {
namespace {

int Mod3(int x) { return ((x % 3) + 3) % 3; }

// Legendre symbol (a | p) for odd prime p: 0 if p | a, +1 if a is a nonzero
// quadratic residue, -1 otherwise.
int Legendre(int a, int p) {
  a = ((a % p) + p) % p;
  if (a == 0)
    return 0;
  int r = 1;
  for (int e = 0; e < (p - 1) / 2; ++e)
    r = (r * a) % p; // a^((p-1)/2) mod p
  return r == 1 ? 1 : -1;
}

} // namespace

int F3Rank(F3Matrix m) {
  if (m.empty())
    return 0;
  const int rows = m.size(), cols = m[0].size();
  int rank = 0;
  for (int c = 0; c < cols && rank < rows; ++c) {
    int piv = -1;
    for (int r = rank; r < rows; ++r)
      if (Mod3(m[r][c]) != 0) {
        piv = r;
        break;
      }
    if (piv < 0)
      continue;
    std::swap(m[rank], m[piv]);
    int inv = (Mod3(m[rank][c]) == 1) ? 1 : 2; // inverse of 1 is 1, of 2 is 2
    for (int j = 0; j < cols; ++j)
      m[rank][j] = Mod3(m[rank][j] * inv);
    for (int r = 0; r < rows; ++r) {
      if (r == rank)
        continue;
      int f = Mod3(m[r][c]);
      if (f == 0)
        continue;
      for (int j = 0; j < cols; ++j)
        m[r][j] = Mod3(m[r][j] - f * m[rank][j]);
    }
    ++rank;
  }
  return rank;
}

bool IsSelfDualTernary(const F3Matrix &g) {
  const int k = g.size();
  if (k == 0)
    return false;
  const int n = g[0].size();
  if (n != 2 * k)
    return false;
  if (F3Rank(g) != k)
    return false;
  for (int i = 0; i < k; ++i)
    for (int j = 0; j < k; ++j) {
      int dot = 0;
      for (int c = 0; c < n; ++c)
        dot += g[i][c] * g[j][c];
      if (Mod3(dot) != 0)
        return false;
    }
  return true;
}

namespace {

// The order-24 Paley conference matrix over GF(23), entries in {0, +1, -1}:
// slot 0 is the infinity border, slot i (1..23) the field element i-1;
// S[i][j] = chi(i - j) off the diagonal, border row +1 / column -1 (skew,
// since 23 == 3 mod 4). Shared by the code and its monomial automorphisms so
// the automorphism signs come from the same matrix the code is built from.
constexpr int kPlessQ = 23;
constexpr int kPlessM = kPlessQ + 1; // 24

std::vector<std::vector<int>> PaleyMatrix() {
  const int q = kPlessQ;
  const int m = kPlessM;
  std::vector<std::vector<int>> s(m, std::vector<int>(m, 0));
  s[0][0] = 0;
  for (int j = 1; j < m; ++j) {
    s[0][j] = 1;  // border row
    s[j][0] = -1; // border column
  }
  for (int i = 1; i < m; ++i)
    for (int j = 1; j < m; ++j)
      s[i][j] = (i == j) ? 0 : Legendre((i - 1) - (j - 1), q);
  return s;
}

int InverseMod(int a, int p) { // a^(p-2) mod p, a != 0
  a = ((a % p) + p) % p;
  int r = 1;
  for (int e = 0; e < p - 2; ++e)
    r = (r * a) % p;
  return r;
}

// A basis of { s in F3^n : A s == 0 (mod 3) } (rows of the result).
F3Matrix F3Nullspace(F3Matrix a, int n) {
  const int rows = a.size();
  std::vector<int> pivot_col;
  int rank = 0;
  for (int c = 0; c < n && rank < rows; ++c) {
    int piv = -1;
    for (int r = rank; r < rows; ++r)
      if (Mod3(a[r][c]) != 0) {
        piv = r;
        break;
      }
    if (piv < 0)
      continue;
    std::swap(a[rank], a[piv]);
    const int inv = (Mod3(a[rank][c]) == 1) ? 1 : 2;
    for (int j = 0; j < n; ++j)
      a[rank][j] = Mod3(a[rank][j] * inv);
    for (int r = 0; r < rows; ++r) {
      if (r == rank)
        continue;
      const int f = Mod3(a[r][c]);
      if (f == 0)
        continue;
      for (int j = 0; j < n; ++j)
        a[r][j] = Mod3(a[r][j] - f * a[rank][j]);
    }
    pivot_col.push_back(c);
    ++rank;
  }
  std::vector<bool> is_pivot(n, false);
  for (int c : pivot_col)
    is_pivot[c] = true;
  F3Matrix basis;
  for (int fc = 0; fc < n; ++fc) {
    if (is_pivot[fc])
      continue;
    std::vector<int> v(n, 0);
    v[fc] = 1;
    for (int r = 0; r < rank; ++r)
      v[pivot_col[r]] = Mod3(-a[r][fc]); // pivot rows are reduced
    basis.push_back(std::move(v));
  }
  return basis;
}

} // namespace

int MoebiusImage(int p, int a, int b, int c, int d, int x) {
  auto mod = [p](int v) { return ((v % p) + p) % p; };
  if (x == p) // infinity -> a/c, or infinity if c == 0
    return (mod(c) == 0) ? p : mod(a * InverseMod(c, p));
  const int den = mod(c * x + d);
  return (den == 0) ? p : mod((a * x + b) * InverseMod(den, p));
}

std::optional<MonomialMap>
MonomialSignsForPermutation(const F3Matrix &g, const std::vector<int> &perm) {
  const int n = perm.size();
  const int k = g.size();
  std::vector<int> pinv(n, -1);
  for (int i = 0; i < n; ++i) {
    CHECK(0 <= perm[i] && perm[i] < n && pinv[perm[i]] == -1)
        << "perm is not a permutation";
    pinv[perm[i]] = i;
  }
  // Unknown s_i (F3, nonzero wanted): for all generators c, c',
  //   sum_i s_i * c[pinv[i]] * c'[i] == 0.
  F3Matrix eqs;
  eqs.reserve(k * k);
  for (int r = 0; r < k; ++r)
    for (int t = 0; t < k; ++t) {
      std::vector<int> row(n);
      for (int i = 0; i < n; ++i)
        row[i] = Mod3(g[r][pinv[i]] * g[t][i]);
      eqs.push_back(std::move(row));
    }
  const F3Matrix null = F3Nullspace(eqs, n);
  // A full-support solution: with a one-dimensional solution space it is the
  // basis vector or nothing; enumerate small spaces exhaustively.
  CHECK_LE(null.size(), 8u) << "unexpectedly large sign solution space";
  long combos = 1;
  for (size_t i = 0; i < null.size(); ++i)
    combos *= 3;
  for (long code = 1; code < combos; ++code) {
    std::vector<int> s(n, 0);
    long rest = code;
    for (const std::vector<int> &v : null) {
      const int coef = rest % 3;
      rest /= 3;
      if (coef == 0)
        continue;
      for (int i = 0; i < n; ++i)
        s[i] = Mod3(s[i] + coef * v[i]);
    }
    bool full = true;
    for (int i = 0; i < n && full; ++i)
      full = (s[i] != 0);
    if (!full)
      continue;
    if (s[n - 1] == 2) // normalize the global sign: sign[n-1] = +1
      for (int i = 0; i < n; ++i)
        s[i] = Mod3(-s[i]);
    MonomialMap m;
    m.perm = perm;
    m.sign.resize(n);
    for (int i = 0; i < n; ++i)
      m.sign[i] = (s[i] == 1) ? 1 : -1;
    CHECK(PreservesCode(g, m)); // the equations say so; make it explicit
    return m;
  }
  return std::nullopt;
}

F3Matrix PlessSymmetryCode() {
  // The symmetry code C(23): G = [I_24 | S], S the order-24 Paley conference
  // matrix reduced mod 3. A Paley conference matrix C of order q+1 satisfies
  // C C^T = q I; with q = 23 == -1 (mod 3) this gives S S^T == -I (mod 3),
  // hence [I | S] is self-dual.
  const int m = kPlessM;
  const std::vector<std::vector<int>> s = PaleyMatrix();
  F3Matrix g(m, std::vector<int>(2 * m, 0));
  for (int i = 0; i < m; ++i) {
    g[i][i] = 1; // identity block
    for (int j = 0; j < m; ++j)
      g[i][m + j] = Mod3(s[i][j]);
  }
  return g;
}

std::vector<int> ApplyMonomial(const MonomialMap &m,
                               const std::vector<int> &x) {
  const int n = m.perm.size();
  CHECK_EQ(static_cast<int>(x.size()), n);
  std::vector<int> y(n, 0);
  for (int i = 0; i < n; ++i)
    y[m.perm[i]] = Mod3(m.sign[m.perm[i]] * x[i]);
  return y;
}

F3Matrix ApplyMonomial(const MonomialMap &m, const F3Matrix &g) {
  F3Matrix out;
  out.reserve(g.size());
  for (const std::vector<int> &row : g)
    out.push_back(ApplyMonomial(m, row));
  return out;
}

MonomialMap ComposeMonomial(const MonomialMap &a, const MonomialMap &b) {
  const int n = a.perm.size();
  CHECK_EQ(static_cast<int>(b.perm.size()), n);
  MonomialMap c;
  c.perm.resize(n);
  c.sign.resize(n);
  for (int i = 0; i < n; ++i) {
    const int j = a.perm[i];
    const int k = b.perm[j];
    c.perm[i] = k;
    c.sign[k] = b.sign[k] * a.sign[j];
  }
  return c;
}

bool IsIdentityMonomial(const MonomialMap &m) {
  for (size_t i = 0; i < m.perm.size(); ++i)
    if (m.perm[i] != static_cast<int>(i) || m.sign[i] != 1)
      return false;
  return true;
}

std::vector<std::vector<int>> MonomialCycles(const MonomialMap &m) {
  const int n = m.perm.size();
  std::vector<bool> seen(n, false);
  std::vector<std::vector<int>> cycles;
  for (int s = 0; s < n; ++s) {
    if (seen[s])
      continue;
    std::vector<int> c;
    for (int t = s; !seen[t]; t = m.perm[t]) {
      seen[t] = true;
      c.push_back(t);
    }
    cycles.push_back(std::move(c));
  }
  return cycles;
}

bool PreservesCode(const F3Matrix &g, const MonomialMap &m) {
  F3Matrix stacked = g;
  for (const std::vector<int> &row : ApplyMonomial(m, g))
    stacked.push_back(row);
  return F3Rank(stacked) == F3Rank(g);
}

MonomialMap PlessMoebiusMonomial(int a, int b, int c, int d) {
  const int q = kPlessQ;
  const int m = kPlessM;
  auto mod = [](int x) { return ((x % q) + q) % q; };
  CHECK_EQ(mod(a * d - b * c), 1)
      << "not in SL2(23): (" << a << "," << b << "," << c << "," << d << ")";
  // pi on the 24 slots of one half: slot 0 = infinity, slot i = element i-1.
  std::vector<int> pi(m);
  for (int slot = 0; slot < m; ++slot) {
    int image;       // slot
    if (slot == 0) { // infinity -> a/c, or infinity if c == 0
      image = (mod(c) == 0) ? 0 : 1 + mod(a * InverseMod(c, q));
    } else {
      const int x = slot - 1;
      const int den = mod(c * x + d);
      image = (den == 0) ? 0 : 1 + mod((a * x + b) * InverseMod(den, q));
    }
    pi[slot] = image;
  }
  std::vector<int> pinv(m, -1);
  for (int s = 0; s < m; ++s) {
    CHECK_EQ(pinv[pi[s]], -1) << "Moebius map is not a bijection";
    pinv[pi[s]] = s;
  }
  // Signs from the Paley matrix, normalized by eps[0] = +1.
  const std::vector<std::vector<int>> S = PaleyMatrix();
  std::vector<int> eps(m, 1);
  for (int j = 1; j < m; ++j) {
    eps[j] = S[0][j] * S[pinv[0]][pinv[j]];
    CHECK(eps[j] == 1 || eps[j] == -1);
  }
  // Equivariance S[pi i][pi j] == eps[pi i] eps[pi j] S[i][j] for all i, j.
  for (int i = 0; i < m; ++i)
    for (int j = 0; j < m; ++j)
      CHECK_EQ(S[pi[i]][pi[j]], eps[pi[i]] * eps[pi[j]] * S[i][j])
          << "Paley matrix not equivariant under (" << a << "," << b << "," << c
          << "," << d << ") at (" << i << "," << j << ")";
  // The same signed permutation on both halves.
  MonomialMap out;
  out.perm.resize(2 * m);
  out.sign.resize(2 * m);
  for (int h = 0; h < 2; ++h)
    for (int s = 0; s < m; ++s) {
      out.perm[h * m + s] = h * m + pi[s];
      out.sign[h * m + pi[s]] = eps[pi[s]];
    }
  CHECK(PreservesCode(PlessSymmetryCode(), out))
      << "Moebius monomial does not preserve the Pless symmetry code";
  return out;
}

namespace {

// CHECKs that m is a fixed-point-free order-3 monomial map on 48 coordinates:
// sixteen 3-cycles, each with sign product +1 (so the fixed space of its
// signed permutation matrix has dimension 16).
void CheckOrder3SixteenCycles(const MonomialMap &m) {
  CHECK(!IsIdentityMonomial(m));
  CHECK(!IsIdentityMonomial(ComposeMonomial(m, m)));
  CHECK(IsIdentityMonomial(ComposeMonomial(ComposeMonomial(m, m), m)))
      << "expected order 3";
  const std::vector<std::vector<int>> cycles = MonomialCycles(m);
  CHECK_EQ(cycles.size(), 16u) << "expected sixteen 3-cycles";
  for (const std::vector<int> &c : cycles) {
    CHECK_EQ(c.size(), 3u) << "expected sixteen 3-cycles";
    int prod = 1;
    for (int slot : c)
      prod *= m.sign[slot];
    CHECK_EQ(prod, 1) << "cycle sign product must be +1 (16-dim fixed space)";
  }
}

} // namespace

MonomialMap PlessOrder3Automorphism() {
  MonomialMap m = PlessMoebiusMonomial(0, 1, 22, 22); // x -> -1/(x+1)
  CheckOrder3SixteenCycles(m);
  return m;
}

MonomialMap QrMoebiusMonomial(int a, int b, int c, int d) {
  constexpr int p = 47;
  auto mod = [](int x) { return ((x % p) + p) % p; };
  CHECK_EQ(mod(a * d - b * c), 1)
      << "not in SL2(47): (" << a << "," << b << "," << c << "," << d << ")";
  // Coordinate j = field element j, coordinate 47 = infinity = the point 47.
  std::vector<int> perm(p + 1);
  for (int x = 0; x <= p; ++x)
    perm[x] = MoebiusImage(p, a, b, c, d, x);
  std::optional<MonomialMap> m =
      MonomialSignsForPermutation(ExtendedQrCode(), perm);
  CHECK(m.has_value()) << "Moebius map (" << a << "," << b << "," << c << ","
                       << d
                       << ") is not a monomial automorphism of the "
                          "extended QR code in this frame";
  return *m;
}

MonomialMap QrOrder3Automorphism() {
  MonomialMap m = QrMoebiusMonomial(0, 1, 46, 46); // x -> -1/(x+1)
  // The lift of PSL2(47) is defined up to a global sign; the permutation has
  // only odd cycles, so exactly one of the two lifts has order 3.
  if (!IsIdentityMonomial(ComposeMonomial(ComposeMonomial(m, m), m)))
    for (int &s : m.sign)
      s = -s;
  CheckOrder3SixteenCycles(m);
  return m;
}

namespace {

using Poly = std::vector<int>; // coeff of x^i at index i, values in {0,1,2}

Poly Trim(Poly p) {
  while (p.size() > 1 && p.back() == 0)
    p.pop_back();
  return p;
}
int Deg(const Poly &p) { // -1 for the zero polynomial
  for (int i = p.size() - 1; i >= 0; --i)
    if (p[i] != 0)
      return i;
  return -1;
}
Poly PolyMul(const Poly &a, const Poly &b) {
  if (Deg(a) < 0 || Deg(b) < 0)
    return {0};
  Poly r(a.size() + b.size() - 1, 0);
  for (size_t i = 0; i < a.size(); ++i)
    for (size_t j = 0; j < b.size(); ++j)
      r[i + j] = Mod3(r[i + j] + a[i] * b[j]);
  return Trim(r);
}
// a mod m (polynomial remainder over F3).
Poly PolyMod(Poly a, const Poly &m) {
  int dm = Deg(m);
  int inv = (m[dm] == 1) ? 1 : 2; // inverse of leading coeff (1 or 2)
  for (int da = Deg(a); da >= dm; da = Deg(a)) {
    int f = Mod3(a[da] * inv);
    if (f != 0)
      for (int j = 0; j <= dm; ++j)
        a[da - dm + j] = Mod3(a[da - dm + j] - f * m[j]);
    a[da] = 0;
  }
  return Trim(a);
}
Poly PolyGcd(Poly a, Poly b) {
  while (Deg(b) >= 0) {
    Poly r = PolyMod(a, b);
    a = b;
    b = r;
  }
  return Trim(a);
}
// a^e mod m.
Poly PolyPowMod(Poly a, uint64_t e, const Poly &m) {
  Poly r = {1};
  a = PolyMod(a, m);
  while (e > 0) {
    if (e & 1)
      r = PolyMod(PolyMul(r, a), m);
    a = PolyMod(PolyMul(a, a), m);
    e >>= 1;
  }
  return r;
}

} // namespace

F3Matrix ExtendedQrCode() {
  // f(x) = (x^47 - 1)/(x - 1) = 1 + x + ... + x^46 factors over F3 into the two
  // degree-23 irreducibles whose roots are the quadratic residues /
  // non-residues mod 47 (ord_47(3) = 23). Either is a valid QR generator
  // polynomial. Split f by Cantor-Zassenhaus equal-degree factorization: gcd(f,
  // a^((3^23-1)/2) - 1).
  const int n = 47;
  Poly f(n, 1);                                // all ones, degree 46
  const uint64_t e = (94143178827ULL - 1) / 2; // (3^23 - 1)/2

  Poly g;
  for (int c = 0; c < 47 && Deg(g) != 23; ++c) {
    Poly a = {c, 1}; // x + c
    Poly b = PolyPowMod(a, e, f);
    if (!b.empty())
      b[0] = Mod3(b[0] - 1); // b - 1
    Poly cand = PolyGcd(f, Trim(b));
    if (Deg(cand) == 23)
      g = cand;
  }
  CHECK_EQ(Deg(g), 23) << "QR generator polynomial not found";

  // [47,24] cyclic code: rows are x^i * g(x), i = 0..23 (no reduction needed
  // since deg(x^23 g) = 46 < 47).
  const int k = 24;
  std::vector<std::vector<int>> g47(k, std::vector<int>(n, 0));
  for (int i = 0; i < k; ++i)
    for (int d = 0; d <= 23; ++d)
      g47[i][i + d] = g[d];

  // Extend to length 48 with a coordinate making the code self-dual: the Gram
  // matrix D = G47 G47^T (mod 3) must equal -col col^T; recover col.
  std::vector<std::vector<int>> D(k, std::vector<int>(k, 0));
  for (int i = 0; i < k; ++i)
    for (int j = 0; j < k; ++j) {
      int dot = 0;
      for (int c = 0; c < n; ++c)
        dot += g47[i][c] * g47[j][c];
      D[i][j] = Mod3(dot);
    }
  int i0 = -1;
  for (int i = 0; i < k; ++i)
    if (D[i][i] != 0) {
      i0 = i;
      break;
    }
  CHECK_GE(i0, 0) << "QR code already self-orthogonal (unexpected)";
  std::vector<int> col(k, 0);
  // col[i0]^2 = -D[i0][i0]; then col[j] = -D[i0][j]/col[i0].
  int c0 = (Mod3(-D[i0][i0]) == 1) ? 1 : 2; // 1^2=1, 2^2=1 (mod 3)
  col[i0] = c0;
  int c0inv = (c0 == 1) ? 1 : 2;
  for (int j = 0; j < k; ++j)
    col[j] = Mod3(-D[i0][j] * c0inv);
  // Verify the rank-1 factorization D == -col col^T.
  for (int i = 0; i < k; ++i)
    for (int j = 0; j < k; ++j)
      CHECK_EQ(D[i][j], Mod3(-col[i] * col[j]))
          << "QR extension: Gram is not rank 1";

  F3Matrix g48(k, std::vector<int>(48, 0));
  for (int i = 0; i < k; ++i) {
    for (int c = 0; c < n; ++c)
      g48[i][c] = g47[i][c];
    g48[i][47] = col[i];
  }
  CHECK(IsSelfDualTernary(g48)) << "extended QR code is not self-dual";
  return g48;
}

} // namespace antipode::lattices
