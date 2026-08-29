#include "sphere_packing/lattices/p48pq.h"

#include "sphere_packing/linalg/lattice_ops.h"
#include "sphere_packing/linalg/linalg.h"

#include "absl/log/check.h"

#include <utility>

namespace antipode::lattices {
namespace {

constexpr int kN = 48;

// Solve A c = rhs over F2 (A is n x n, values in {0,1}); CHECK-fails if there
// is no solution. Used to find the characteristic vector, where A = Gram mod 2
// is invertible (the lattice is unimodular).
std::vector<int> SolveF2(std::vector<std::vector<int>> a,
                         std::vector<int> rhs) {
  const int n = a.size();
  for (int i = 0; i < n; ++i)
    a[i].push_back(rhs[i] & 1);
  int row = 0;
  std::vector<int> where(n, -1);
  for (int col = 0; col < n && row < n; ++col) {
    int piv = -1;
    for (int r = row; r < n; ++r)
      if (a[r][col] & 1) {
        piv = r;
        break;
      }
    if (piv < 0)
      continue;
    std::swap(a[row], a[piv]);
    for (int r = 0; r < n; ++r)
      if (r != row && (a[r][col] & 1))
        for (int c = 0; c <= n; ++c)
          a[r][c] ^= a[row][c];
    where[col] = row++;
  }
  std::vector<int> c(n, 0);
  for (int col = 0; col < n; ++col)
    if (where[col] >= 0)
      c[col] = a[where[col]][n] & 1;
  return c;
}

// A(C) = { x in Z^48 : x mod 3 in C }, in units 1/sqrt(3): basis from the code
// lifts plus 3*Z^48.
IntMat ConstructionABasis(const F3Matrix &code) {
  std::vector<IntVec> gens;
  for (const std::vector<int> &row : code) {
    IntVec v(kN);
    for (int j = 0; j < kN; ++j)
      v.Set(j, static_cast<long>(((row[j] % 3) + 3) % 3));
    gens.push_back(std::move(v));
  }
  for (int i = 0; i < kN; ++i) {
    IntVec v(kN);
    v.Set(i, 3);
    gens.push_back(std::move(v));
  }
  return linalg::HermiteBasis(IntMat::FromRows(gens));
}

bool IsEvenUnimodular(const IntMat &basis, const Int &scale) {
  IntMat g = linalg::Gram(basis);
  const long n = basis.Rows();
  for (long i = 0; i < n; ++i)
    for (long j = 0; j < n; ++j) {
      if (g(i, j) % scale != 0)
        return false; // actual Gram integral
      if (i == j && (g(i, j) / scale) % 2 != 0)
        return false; // even diagonal
    }
  return linalg::Det(g) == IPow(scale, n); // det of actual Gram == 1
}

} // namespace

P48Lattice BuildP48(const F3Matrix &code, const std::string &name,
                    bool prove_min_norm) {
  CHECK(IsSelfDualTernary(code)) << name << ": code is not self-dual";

  // Lambda0 = A(C) (units 1/sqrt3), odd unimodular: det(Gram) = 3^48.
  IntMat b = ConstructionABasis(code);
  CHECK_EQ(b.Rows(), static_cast<long>(kN));
  IntMat gram_int = linalg::Gram(b);
  CHECK_EQ(linalg::Det(gram_int), IPow(Int(3), 48))
      << name << ": Lambda0 not unimodular";
  // Actual Gram G = gram_int / 3 (integral since the code is self-orthogonal).
  IntMat G(kN, kN);
  for (int i = 0; i < kN; ++i)
    for (int j = 0; j < kN; ++j)
      // gram_int(i,j) mod 3
      CHECK_EQ(fmpz_fdiv_ui(gram_int.Entry(i, j), 3), 0ul)
          << name << ": Lambda0 Gram not divisible by 3";
  fmpz_mat_scalar_divexact_si(G.raw(), gram_int.raw(), 3); // G = gram_int / 3

  // Characteristic vector chi = sum c_k b_k with (G mod 2) c = diag(G) mod 2.
  std::vector<std::vector<int>> A2(kN, std::vector<int>(kN));
  std::vector<int> rhs(kN);
  for (int i = 0; i < kN; ++i) {
    rhs[i] = fmpz_is_even(G.Entry(i, i)) ? 0 : 1; // G(i,i) mod 2
    for (int j = 0; j < kN; ++j)
      A2[i][j] = fmpz_is_even(G.Entry(i, j)) ? 0 : 1; // G(i,j) mod 2
  }
  std::vector<int> c = SolveF2(A2, rhs);
  IntVec chi(kN);
  for (int k = 0; k < kN; ++k)
    if (c[k] & 1)
      _fmpz_vec_add(chi.data(), chi.data(), b.RowPtr(k), kN); // chi += b_row_k

  // gamma_i = <chi, b_i>_actual = Dot(chi, b_i)/3; must satisfy gamma_i ==
  // G[i][i] (mod 2) (characteristic property).
  IntVec gamma(kN);
  int i0 = -1;
  for (int i = 0; i < kN; ++i) {
    Int dot = base::Dot(chi.data(), b.RowPtr(i), kN);
    CHECK(dot % 3 == 0);
    gamma.Set(i, dot / 3);
    CHECK((gamma[i] - G(i, i)) % 2 == 0) << name << ": chi not characteristic";
    if (i0 < 0 && gamma[i] % 2 != 0)
      i0 = i;
  }
  CHECK_GE(i0, 0) << name << ": Lambda0 unexpectedly even";

  // Even sublattice Lambda_e = { sum a_i b_i : sum a_i gamma_i even }.
  IntMat kmat(1, kN + 1);
  for (int i = 0; i < kN; ++i)
    kmat.Set(0, i, gamma[i]);
  kmat.Set(0, kN, -2);
  IntMat kernel = linalg::IntegerKernel(kmat);
  std::vector<IntVec> le_gens;
  for (long r = 0; r < kernel.Rows(); ++r) {
    IntVec x(kN);
    for (int i = 0; i < kN; ++i)
      if (!fmpz_is_zero(kernel.Entry(r, i)))
        // x += kernel(r,i) * b_row_i  (x = sum_i coeff_i b_i)
        _fmpz_vec_scalar_addmul_fmpz(x.data(), b.RowPtr(i), kN,
                                     kernel.Entry(r, i));
    le_gens.push_back(std::move(x));
  }
  // LLL-reduce after HermiteBasis: the plain Hermite reduction can blow up the
  // entry sizes, which would make the later BKZ reduction crawl.
  IntMat le3 = linalg::LLLReduce(
      linalg::HermiteBasis(IntMat::FromRows(le_gens))); // units 1/sqrt3
  CHECK_EQ(le3.Rows(), static_cast<long>(kN));
  CHECK_EQ(linalg::Det(linalg::Gram(le3)), Int(4) * IPow(Int(3), 48))
      << name << ": Lambda_e is not index 2";

  // Both even 2-neighbours, in units 1/(2 sqrt3) (double the 1/sqrt3 coords):
  //   N0 = Lambda_e + Z*(chi/2),   glue g = chi (in 1/(2 sqrt3) units)
  //   N1 = Lambda_e + Z*(chi/2 + v1),  v1 = b[i0] (an odd vector of Lambda0)
  auto make_neighbor = [&](const IntVec &glue) {
    std::vector<IntVec> gens;
    for (long i = 0; i < le3.Rows(); ++i) {
      IntVec r(kN);
      // r = 2 * le3_row_i
      _fmpz_vec_scalar_mul_si(r.data(), le3.RowPtr(i), kN, 2);
      gens.push_back(std::move(r));
    }
    gens.push_back(glue);
    return linalg::LLLReduce(linalg::HermiteBasis(IntMat::FromRows(gens)));
  };
  const Int scale(12);
  // The two even unimodular neighbours (units 1/(2 sqrt3)), glued by chi/2 and
  // by chi/2 + v1 (v1 an odd vector). Exactly one has minimal norm 4; the other
  // is P48 (min norm 6). We identify the min-4 one with a node-budgeted
  // short-vector probe: a norm-4 vector, if present, is found almost
  // immediately, whereas proving the min-6 lattice has none would need a full
  // (slow) empty-ball search.
  IntVec glue0 = chi;
  IntVec glue1(kN);
  // glue1 = 2 * b_row_i0
  _fmpz_vec_scalar_mul_si(glue1.data(), b.RowPtr(i0), kN, 2);
  _fmpz_vec_add(glue1.data(), glue1.data(), chi.data(), kN); // glue1 += chi
  // Strongly reduce each neighbour once and reuse the reduced basis for every
  // enumeration below (BKZ reduction is the dominant cost).
  IntMat cand[2] = {linalg::StrongReduce(make_neighbor(glue0)),
                    linalg::StrongReduce(make_neighbor(glue1))};
  CHECK(IsEvenUnimodular(cand[0], scale)) << name << ": N0 not even unimodular";
  CHECK(IsEvenUnimodular(cand[1], scale)) << name << ": N1 not even unimodular";

  const long kProbeBudget = 2'000'000;
  linalg::ShortVectorProbe pr0 = linalg::ProbeShortVector(
      cand[0], Int(4) * scale, kProbeBudget, /*already=*/true);
  linalg::ShortVectorProbe pr1 = linalg::ProbeShortVector(
      cand[1], Int(4) * scale, kProbeBudget, /*already=*/true);
  CHECK(pr0.found != pr1.found)
      << name << ": expected exactly one neighbour to have a norm-4 vector";
  int p48_idx = pr0.found ? 1 : 0; // the min-6 neighbour is the one without
  IntMat p48 = std::move(cand[p48_idx]);

  // No norm-2 vector (Dot <= 24); fast because the radius is well below min.
  CHECK(!linalg::HasShortVector(p48, Int(2) * scale, /*already_reduced=*/true))
      << name << ": P48 has a norm-2 vector";

  // Exhibit a norm-6 vector: 6(e_0 - e_1) in these units has norm 72/12 = 6 and
  // lies in P48 (it is sqrt(3)(e_0 - e_1), a codeword-0 vector of Lambda_e).
  IntVec witness(kN);
  witness.Set(0, 6);
  witness.Set(1, -6);
  CHECK_EQ(Norm2(witness), Int(72));
  linalg::CoordinatesInBasis(p48, IntMat::FromRows({witness})); // in P48?

  // Optional exact proof that P48 itself has no norm-4 vector (min norm exactly
  // 6). Expensive: a full dim-48 shortest-vector computation.
  if (prove_min_norm)
    CHECK_EQ(linalg::MinNorm2Svp(p48), Int(6) * scale)
        << name << ": min norm is not 6";

  P48Lattice out;
  out.name = name;
  out.basis = std::move(p48);
  out.scale = scale;
  return out;
}

IntVec P48RootVector(int i, int j, int sign) {
  IntVec v(kP48Dim);
  v.Set(i, 6);
  v.Set(j, 6 * sign);
  return v;
}

IntMat MonomialMatrix(const MonomialMap &m) {
  const long n = m.perm.size();
  CHECK_EQ(static_cast<long>(m.sign.size()), n);
  IntMat out(n, n);
  for (long i = 0; i < n; ++i)
    out.Set(i, m.perm[i], m.sign[m.perm[i]]);
  return out;
}

} // namespace antipode::lattices
