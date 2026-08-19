#include "sphere_packing/lattices/leech.h"

#include "sphere_packing/lattices/golay.h"
#include "sphere_packing/linalg/lattice_ops.h"
#include "sphere_packing/linalg/linalg.h"

#include "absl/log/check.h"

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

} // namespace antipode::lattices
