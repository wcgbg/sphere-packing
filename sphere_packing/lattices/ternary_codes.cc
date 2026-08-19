#include "sphere_packing/lattices/ternary_codes.h"

#include "absl/log/check.h"

#include <cstdint>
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

F3Matrix PlessSymmetryCode() {
  // The symmetry code C(23): G = [I_24 | S], S the order-24 Paley conference
  // matrix reduced mod 3. Index 0 is the "infinity" border coordinate; indices
  // 1..23 are the field elements 0..22 of GF(23). A Paley conference matrix C
  // of order q+1 satisfies C C^T = q I; with q = 23 == -1 (mod 3) this gives S
  // S^T == -I (mod 3), hence [I | S] is self-dual.
  const int q = 23;
  const int m = q + 1; // 24
  std::vector<std::vector<int>> s(m, std::vector<int>(m, 0));
  s[0][0] = 0;
  for (int j = 1; j < m; ++j) {
    s[0][j] = 1;  // border row
    s[j][0] = -1; // border column (skew, since 23 == 3 mod 4)
  }
  for (int i = 1; i < m; ++i)
    for (int j = 1; j < m; ++j)
      s[i][j] = (i == j) ? 0 : Legendre((i - 1) - (j - 1), q);

  F3Matrix g(m, std::vector<int>(2 * m, 0));
  for (int i = 0; i < m; ++i) {
    g[i][i] = 1; // identity block
    for (int j = 0; j < m; ++j)
      g[i][m + j] = Mod3(s[i][j]);
  }
  return g;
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
