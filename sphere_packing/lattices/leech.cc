#include "sphere_packing/lattices/leech.h"

#include "sphere_packing/lattices/golay.h"
#include "sphere_packing/linalg/lattice_ops.h"
#include "sphere_packing/linalg/linalg.h"

#include "absl/log/check.h"

#include <bit>

namespace antipode::lattices {

bool InLeech(const IntVec &a) {
  CHECK_EQ(a.size(), static_cast<long>(kLeechDim));
  // Common parity m.
  long m = (a[0] % 2).get_si();
  if (m < 0)
    m += 2;
  for (long i = 0; i < a.size(); ++i)
    if (((a[i] - m) % 2) != 0)
      return false;
  // Support of { a_i == m+2 (mod 4) } must be a Golay codeword.
  uint32_t support = 0;
  for (int i = 0; i < kLeechDim; ++i) {
    long r = (a[i] % 4).get_si();
    r = ((r % 4) + 4) % 4;
    if (r == ((m + 2) % 4))
      support |= (1u << i);
  }
  if (!InGolay(support))
    return false;
  // sum(a) == 4m (mod 8).
  return ((a.Sum() - 4 * m) % 8) == 0;
}

namespace {

// Build the 24x24 Leech basis as the integer solution lattice of the defining
// congruences, with m the common parity a_0 mod 2:
//   C1: a_i - a_0 == 0 (mod 2)      for i = 1..23
//   C2: sum_i h_i a_i == 0 (mod 4)  for each Golay generator h
//   C3: sum_i a_i - 4 a_0 == 0 (mod 8)
// A vector a is in the lattice iff there is an integer y with M*(a;y) = 0,
// where M = [A | -diag(moduli)]; the integer kernel projected onto the
// a-coordinates generates the lattice.
IntMat BuildLeechBasis() {
  const int n = kLeechDim;
  std::vector<IntVec> rows; // congruence coefficient rows (length n)
  std::vector<int> mods;

  for (int i = 1; i < n; ++i) { // C1
    IntVec r(n);
    r.Set(i, 1);
    r.Set(0, -1);
    rows.push_back(std::move(r));
    mods.push_back(2);
  }
  for (uint32_t h : GolayGenerators()) { // C2
    IntVec r(n);
    for (int i = 0; i < n; ++i)
      if (h & (1u << i))
        r.Set(i, 1);
    rows.push_back(std::move(r));
    mods.push_back(4);
  }
  { // C3
    IntVec r(n, 1L);
    r.Set(0, -3); // sum - 4*a_0 = -3*a_0 + sum_{i>=1} a_i
    rows.push_back(std::move(r));
    mods.push_back(8);
  }

  const long m = static_cast<long>(rows.size());
  // M = [A | -diag(mods)], size m x (n + m).
  IntMat M(m, n + m);
  for (long i = 0; i < m; ++i) {
    // M row i = congruence coeffs
    _fmpz_vec_set(M.RowPtr(i), rows[i].data(), n);
    M.Set(i, n + i, -mods[i]);
  }
  IntMat ker = linalg::IntegerKernel(M);
  // Project kernel rows onto the a-coordinates (first n columns).
  IntMat gens(ker.Rows(), n);
  for (long i = 0; i < ker.Rows(); ++i)
    _fmpz_vec_set(gens.RowPtr(i), ker.RowPtr(i), n); // keep first n coords
  IntMat basis = linalg::HermiteBasis(gens);
  CHECK_EQ(basis.Rows(), static_cast<long>(n)) << "Leech basis rank";
  return basis;
}

} // namespace

const IntMat &LeechBasis() {
  static const IntMat b = BuildLeechBasis();
  return b;
}

const std::vector<IntVec> &LeechMinimalVectors() {
  static const std::vector<IntVec> v =
      linalg::EnumerateShortVectors(LeechBasis(), Int(32));
  return v;
}

std::vector<IntVec> LeechSqrt2ERows(int m) {
  CHECK_GE(m, 6);
  CHECK_LE(m, 8);
  // The lexicographically first weight-8 Golay codeword: the coordinates its
  // bits select carry the sqrt(2)E8 section (leech.h).
  uint32_t octad = 0;
  for (uint32_t w : GolayCodewords())
    if (std::popcount(w) == 8) {
      octad = w;
      break;
    }
  CHECK_NE(octad, 0u) << "no weight-8 Golay codeword";
  std::vector<int> pos;
  for (int i = 0; i < kLeechDim; ++i)
    if ((octad >> i) & 1u)
      pos.push_back(i);
  CHECK_EQ(pos.size(), 8u);
  // 4 * the E-series simple roots (Bourbaki: the chain a1-a3-a4-...-a8 with a2
  // attached to a4), so <4a, 4b> = Dot/8 = 2(a,b), the Gram of sqrt(2)E_m.
  const int kFour[8][8] = {
      {2, -2, -2, -2, -2, -2, -2, 2}, // a1 = (e1+e8-e2-...-e7)/2
      {4, 4, 0, 0, 0, 0, 0, 0},       // a2 = e1+e2
      {-4, 4, 0, 0, 0, 0, 0, 0},      // a3 = e2-e1
      {0, -4, 4, 0, 0, 0, 0, 0},      // a4 = e3-e2
      {0, 0, -4, 4, 0, 0, 0, 0},      // a5 = e4-e3
      {0, 0, 0, -4, 4, 0, 0, 0},      // a6 = e5-e4
      {0, 0, 0, 0, -4, 4, 0, 0},      // a7 = e6-e5
      {0, 0, 0, 0, 0, -4, 4, 0},      // a8 = e7-e6
  };
  std::vector<IntVec> rows;
  for (int r = 0; r < m; ++r) {
    IntVec v(kLeechDim);
    for (int c = 0; c < 8; ++c)
      v.Set(pos[c], kFour[r][c]);
    CHECK(InLeech(v)) << "sqrt(2)E8 row " << r << " is not a Leech vector";
    CHECK_EQ(Norm2(v), Int(32)) << "sqrt(2)E8 row " << r << " is not minimal";
    rows.push_back(std::move(v));
  }
  return rows;
}

} // namespace antipode::lattices
