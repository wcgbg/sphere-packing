#include "sphere_packing/linalg/linalg.h"

#include "gtest/gtest.h"

#include <random>
#include <vector>

namespace antipode::linalg {
namespace {

IntMat Identity(int n) { return IntMat::Identity(n); }

// Lattice determinant (det of Gram) of a basis given by rows.
Int LatticeDet(const IntMat &B) { return Det(Gram(B)); }

TEST(Linalg, DetBasic) {
  EXPECT_EQ(Det(Identity(5)), Int(1));
  EXPECT_EQ(Det({{2, 1}, {1, 3}}), Int(5));
  // Rank-deficient -> 0.
  EXPECT_EQ(Det({{1, 2}, {2, 4}}), Int(0));
  // A larger known determinant.
  EXPECT_EQ(Det({{2, -1, 0}, {-1, 2, -1}, {0, -1, 2}}),
            Int(4)); // A3 Cartan determinant
}

TEST(Linalg, GramAndLatticeDet) {
  // Z^n has determinant 1.
  EXPECT_EQ(LatticeDet(Identity(4)), Int(1));
}

// A_n = { x in Z^{n+1} : sum = 0 } has lattice determinant n+1.
TEST(Linalg, RootLatticeAnDeterminants) {
  for (int n = 1; n <= 5; ++n) {
    IntMat amb = Identity(n + 1);
    IntMat ones(1, n + 1);
    for (int j = 0; j <= n; ++j)
      ones.Set(0, j, 1);
    IntMat An = IntersectOrthogonal(amb, ones);
    EXPECT_EQ(An.Rows(), n) << "dim of A" << n;
    EXPECT_EQ(LatticeDet(An), Int(n + 1)) << "det of A" << n;
  }
}

// D4 = { x in Z^4 : sum even } has determinant 4.
TEST(Linalg, D4Determinant) {
  IntMat gens = {
      {2, 0, 0, 0}, {1, 1, 0, 0}, {1, 0, 1, 0}, {1, 0, 0, 1}, {1, -1, 0, 0},
  };
  IntMat basis = HermiteBasis(gens);
  EXPECT_EQ(basis.Rows(), 4);
  EXPECT_EQ(LatticeDet(basis), Int(4));
}

TEST(Linalg, IntegerKernelSumZero) {
  IntMat A = {{1, 1, 1}}; // 1x3
  IntMat ker = IntegerKernel(A);
  EXPECT_EQ(ker.Rows(), 2);
  IntVec ones = {1, 1, 1};
  for (long i = 0; i < ker.Rows(); ++i)
    EXPECT_EQ(Dot(ker.RowVec(i), ones), Int(0));
  // The kernel is saturated and rank 2 -> its Gram det equals det(A2) = 3.
  EXPECT_EQ(LatticeDet(ker), Int(3));
}

TEST(Linalg, IntegerKernelFullRankEmpty) {
  EXPECT_TRUE(IntegerKernel(Identity(3)).Empty());
}

TEST(Linalg, IntegerKernelRankDeficient) {
  // Two proportional rows -> rank 1 -> kernel dimension 2 in Z^3.
  IntMat A = {{1, 2, 3}, {2, 4, 6}};
  IntMat ker = IntegerKernel(A);
  EXPECT_EQ(ker.Rows(), 2);
  IntVec r0 = {1, 2, 3};
  IntVec r1 = {2, 4, 6};
  for (long i = 0; i < ker.Rows(); ++i) {
    EXPECT_EQ(Dot(ker.RowVec(i), r0), Int(0));
    EXPECT_EQ(Dot(ker.RowVec(i), r1), Int(0));
  }
}

// The load-bearing saturation property: IntegerKernel returns the FULL kernel
// lattice, so kernel-of-kernel computes the saturation of a row span
// (spec section 3.2, recipe 2).
TEST(Linalg, KernelTwiceSaturates) {
  IntMat C = {{2, 4}}; // index-2 sublattice of Z*(1,2)
  IntMat sat = IntegerKernel(IntegerKernel(C));
  ASSERT_EQ(sat.Rows(), 1);
  IntMat expect = {{1, 2}};
  EXPECT_EQ(HermiteBasis(sat), HermiteBasis(expect));
}

TEST(Linalg, FixedSublatticeCoordinateCycle) {
  // Z^3 under the coordinate 3-cycle: fixed sublattice Z(1,1,1).
  IntMat sigma = {{0, 1, 0}, {0, 0, 1}, {1, 0, 0}};
  IntMat f = FixedSublattice(Identity(3), sigma);
  ASSERT_EQ(f.Rows(), 1);
  EXPECT_EQ(HermiteBasis(f), HermiteBasis(IntMat{{1, 1, 1}}));
}

TEST(Linalg, FixedSublatticeSigns) {
  IntMat swap = {{0, 1}, {1, 0}};
  EXPECT_EQ(HermiteBasis(FixedSublattice(Identity(2), swap)),
            HermiteBasis(IntMat{{1, 1}}));
  IntMat signed_swap = {{0, -1}, {-1, 0}};
  EXPECT_EQ(HermiteBasis(FixedSublattice(Identity(2), signed_swap)),
            HermiteBasis(IntMat{{1, -1}}));
  IntMat minus = {{-1, 0}, {0, -1}};
  EXPECT_TRUE(FixedSublattice(Identity(2), minus).Empty());
  EXPECT_EQ(FixedSublattice(Identity(2), Identity(2)).Rows(), 2);
}

TEST(Linalg, FixedSublatticeIsSaturatedInLattice) {
  // In 2Z^2 the swap fixes (2,2): saturation is in Lambda, not in Z^n.
  IntMat b = {{2, 0}, {0, 2}};
  IntMat swap = {{0, 1}, {1, 0}};
  EXPECT_EQ(HermiteBasis(FixedSublattice(b, swap)),
            HermiteBasis(IntMat{{2, 2}}));
  // Coefficient-space view: the kernel is the full fixed lattice, so a
  // vector fixed by sigma that lies in Lambda is always found.
  IntMat b2 = {{1, 1}, {0, 2}}; // index-2 sublattice of Z^2 containing (1,1)
  EXPECT_EQ(HermiteBasis(FixedSublattice(b2, swap)),
            HermiteBasis(IntMat{{1, 1}}));
}

TEST(Linalg, SaturateRowSpanBasic) {
  // Index-2 sublattice of Z*(1,2) saturates to Z*(1,2).
  IntMat sat = SaturateRowSpan({{2, 4}});
  ASSERT_EQ(sat.Rows(), 1);
  IntMat expect = {{1, 2}};
  EXPECT_EQ(HermiteBasis(sat), HermiteBasis(expect));
}

TEST(Linalg, SaturateRowSpanRankDeficient) {
  // Rank 1 from two proportional non-primitive rows.
  IntMat sat = SaturateRowSpan({{2, 4, 6}, {3, 6, 9}});
  ASSERT_EQ(sat.Rows(), 1);
  IntMat expect = {{1, 2, 3}};
  EXPECT_EQ(HermiteBasis(sat), HermiteBasis(expect));
}

TEST(Linalg, HermiteBasisRedundantZn) {
  // Redundant generators that span all of Z^2 (they include (1,0) and (0,1)).
  IntMat gens = {{1, 0}, {0, 1}, {1, 1}, {3, 1}};
  IntMat basis = HermiteBasis(gens);
  EXPECT_EQ(basis.Rows(), 2);
  EXPECT_EQ(LatticeDet(basis), Int(1)); // spans all of Z^2 (covolume 1)
}

TEST(Linalg, HermiteBasisIndex2Sublattice) {
  // These span the index-2 sublattice <(1,1),(0,2)> of Z^2: covolume 2, so the
  // Gram determinant is 4.
  IntMat gens = {{2, 0}, {0, 2}, {1, 1}, {3, 1}};
  IntMat basis = HermiteBasis(gens);
  EXPECT_EQ(basis.Rows(), 2);
  EXPECT_EQ(LatticeDet(basis), Int(4));
}

TEST(Linalg, AdjugateDefiningIdentity) {
  IntMat a = {{2, 1, 0}, {1, 3, -1}, {0, -1, 4}};
  IntMat adj = Adjugate(a);
  Int d = Det(a);
  IntMat prod(3, 3);
  // prod = a * adj (should be det*I)
  fmpz_mat_mul(prod.raw(), a.raw(), adj.raw());
  IntMat expect(3, 3);
  for (int i = 0; i < 3; ++i)
    expect.Set(i, i, d);
  EXPECT_EQ(prod, expect);
}

TEST(Linalg, SolveIntegerCombinationIdentity) {
  IntMat B = Identity(3);
  IntMat vecs = {{2, 3, 5}};
  IntMat t = CoordinatesInBasis(B, vecs);
  EXPECT_EQ(t.RowVec(0), (IntVec{2, 3, 5}));
}

TEST(Linalg, SolveIntegerCombinationSkewBasis) {
  IntMat B = {{1, 1, 0}, {0, 1, 1}, {0, 0, 1}};
  // target = 2*b0 + 3*b1 - 1*b2 = (2, 5, 2)
  IntMat vecs = {{2, 5, 2}};
  IntMat t = CoordinatesInBasis(B, vecs);
  EXPECT_EQ(t.RowVec(0), (IntVec{2, 3, -1}));
}

// x * A == t evaluated exactly.
IntVec Apply(const IntVec &x, const IntMat &A) {
  IntVec chk(A.Cols());
  for (long a = 0; a < A.Rows(); ++a)
    if (!fmpz_is_zero(x.at(a)))
      // chk += x_a * A_row_a  (chk = x * A)
      _fmpz_vec_scalar_addmul_fmpz(chk.data(), A.RowPtr(a), A.Cols(), x.at(a));
  return chk;
}

// True when the rows of `basis` are Q-independent and span a SATURATED (pure)
// sublattice of Z^n -- i.e. Z^n / rowspan(basis) is torsion-free. The Smith
// normal form decides both at once: the rank is the number of nonzero
// elementary divisors, and the quotient is torsion-free exactly when every one
// of them is 1. fmpz_mat_snf is an entry point linalg.cc never calls, so this
// leans on nothing under test.
bool IsSaturatedBasis(const IntMat &basis) {
  const long d = basis.Rows();
  if (d > basis.Cols())
    return false; // more rows than the ambient dimension: cannot be independent
  IntMat s(d, basis.Cols());
  fmpz_mat_snf(s.raw(), basis.raw()); // s = SmithNormalForm(basis)
  for (long i = 0; i < d; ++i)
    if (s(i, i) != Int(1))
      return false; // 0 => rows dependent; >1 => torsion => not saturated
  return true;
}

// t lies in the integer row-span of A exactly when appending it leaves the row
// lattice unchanged -- and the canonical HNF is a complete invariant of that
// lattice, so equal HNFs iff equal lattices. This is ground truth for the
// boolean TrySolveIntegerLinear returns (which is all the deleted oracle ever
// pinned: the x it returns is not unique).
bool InIntegerRowSpan(const IntMat &A, const IntVec &t) {
  IntMat stacked(A.Rows() + 1, A.Cols());
  for (long i = 0; i < A.Rows(); ++i)
    stacked.SetRow(i, A.RowVec(i));
  stacked.SetRow(A.Rows(), t);
  return HermiteBasis(stacked) == HermiteBasis(A);
}

TEST(Linalg, SolveIntegerLinearSquare) {
  // x * A = t with A the 2x2 identity -> x = t.
  IntMat A = Identity(2);
  IntVec x;
  ASSERT_TRUE(TrySolveIntegerLinear(A, {3, -7}, &x));
  EXPECT_EQ(x, (IntVec{3, -7}));
}

TEST(Linalg, SolveIntegerLinearOverdetermined) {
  // A is 3x2 of rank 2; t lies in the row-span (t = A[0] + 2*A[2]).
  IntMat A = {{1, 0}, {0, 1}, {1, 1}};
  IntVec t = {3, 2};
  IntVec x;
  ASSERT_TRUE(TrySolveIntegerLinear(A, t, &x));
  // Verify x * A == t (the particular x need not be unique).
  EXPECT_EQ(Apply(x, A), t);
}

TEST(Linalg, SolveIntegerLinearUnsolvableNonInteger) {
  // Row-span of A over Z is 2*Z (both rows even); an odd target is unreachable.
  IntMat A = {{2, 0}, {0, 2}};
  IntVec x;
  EXPECT_FALSE(TrySolveIntegerLinear(A, {1, 0}, &x));
}

TEST(Linalg, SolveIntegerLinearUnsolvableOutOfSpan) {
  // A has rank 1 (row-span is multiples of (1,1)); (1,0) is not in the span.
  IntMat A = {{1, 1}, {2, 2}};
  IntVec x;
  EXPECT_FALSE(TrySolveIntegerLinear(A, {1, 0}, &x));
  // A vector in the span succeeds.
  EXPECT_TRUE(TrySolveIntegerLinear(A, {5, 5}, &x));
}

// ---- Property tests over random inputs. Each function is pinned by a
// mathematical characterization computed WITHOUT it: determinants and Hermite
// bases are PLANTED (built so the answer is known by construction), and where
// an oracle is unavoidable it uses a FLINT entry point linalg.cc never calls --
// fmpz_mat_rank (fraction-free LU), fmpz_mat_snf (Smith form),
// fmpz_mat_is_in_hnf -- so no test leans on the routine it is checking. The
// dependency order is Det, HermiteBasis, IntegerKernel (all self-contained),
// then SaturateRowSpan and TrySolveIntegerLinear on top of those. ----

class LinalgRandom : public ::testing::Test {
protected:
  std::mt19937 rng_{20260709};

  IntMat RandomMat(int r, int c, int lo, int hi) {
    std::uniform_int_distribution<int> d(lo, hi);
    IntMat m(r, c);
    for (int i = 0; i < r; ++i)
      for (int j = 0; j < c; ++j)
        m.Set(i, j, static_cast<long>(d(rng_)));
    return m;
  }

  // A random unimodular n x n matrix: the identity under `ops` random
  // elementary row operations, so |det| = 1 and its rows are a basis of Z^n BY
  // CONSTRUCTION -- no linear algebra needed to know that.
  IntMat RandomUnimodular(long n, int ops) {
    IntMat u = IntMat::Identity(n);
    if (n == 0)
      return u;
    std::uniform_int_distribution<long> row(0, n - 1);
    std::uniform_int_distribution<int> mult(-2, 2);
    for (int t = 0; t < ops; ++t) {
      const long i = row(rng_), j = row(rng_);
      if (i == j) {
        _fmpz_vec_neg(u.RowPtr(i), u.RowPtr(i), n); // u row i *= -1
        continue;
      }
      const Int q(mult(rng_));
      // u row i += q * u row j (elementary op: leaves |det| = 1)
      _fmpz_vec_scalar_addmul_fmpz(u.RowPtr(i), u.RowPtr(j), n, q.raw());
      fmpz_mat_swap_rows(u.raw(), nullptr, i, j); // swap rows i and j of u
    }
    return u;
  }

  // A random r x c matrix (r <= c) already in FLINT's canonical row HNF: pivot
  // columns strictly increasing, pivots positive, entries above a pivot reduced
  // into [0, pivot), other columns free. Built directly, so it IS the answer
  // HermiteBasis must reproduce from any generating set of its row lattice.
  IntMat RandomCanonicalHnf(long r, long c) {
    IntMat h(r, c);
    if (r == 0)
      return h;            // 0 rows, but the ambient width c is preserved
    std::vector<long> piv; // pivot column of row i
    std::vector<long> row_of_col(c, -1); // inverse map (-1: not a pivot column)
    for (long j = 0; j < c && static_cast<long>(piv.size()) < r; ++j) {
      // Selection sampling: a uniform random r-subset of the columns, in order.
      const long need = r - static_cast<long>(piv.size());
      if (std::uniform_int_distribution<long>(1, c - j)(rng_) <= need) {
        row_of_col[j] = static_cast<long>(piv.size());
        piv.push_back(j);
      }
    }
    for (long i = 0; i < r; ++i)
      h.Set(i, piv[i],
            static_cast<long>(std::uniform_int_distribution<int>(1, 5)(rng_)));
    for (long i = 0; i < r; ++i)
      for (long j = piv[i] + 1; j < c; ++j) {
        const long k = row_of_col[j]; // pivots increase, so k > i or k < 0 here
        if (k > i) {
          // above pivot k: the canonical form reduces this into [0,piv)
          h.Set(i, j,
                static_cast<long>(std::uniform_int_distribution<long>(
                    0, h(k, j).get_si() - 1)(rng_)));
        } else if (k < 0) {
          // free column: unconstrained
          h.Set(i, j,
                static_cast<long>(
                    std::uniform_int_distribution<int>(-4, 4)(rng_)));
        }
      }
    return h;
  }
};

// Planted determinant: m = l*u with l unit lower triangular (det 1) and u upper
// triangular, so det(m) = prod(diag u) with no linear algebra in the
// expectation; random row swaps then flip the sign. Covers the singular case (a
// zero on u's diagonal) and matrices needing pivoting -- neither of which
// uniform random matrices essentially ever are.
TEST_F(LinalgRandom, DetPlantedTriangularProduct) {
  std::uniform_int_distribution<int> off(-3, 3);
  std::uniform_int_distribution<int> diag(-4, 4); // 0 allowed => singular
  std::uniform_int_distribution<int> nswaps(0, 3);
  for (int trial = 0; trial < 100; ++trial) {
    const long n = 1 + trial % 6;
    IntMat l = IntMat::Identity(n), u(n, n);
    for (long i = 0; i < n; ++i) {
      for (long j = 0; j < i; ++j)
        l.Set(i, j, static_cast<long>(off(rng_)));
      u.Set(i, i, static_cast<long>(diag(rng_)));
      for (long j = i + 1; j < n; ++j)
        u.Set(i, j, static_cast<long>(off(rng_)));
    }
    Int want(1);
    for (long i = 0; i < n; ++i)
      want *= u(i, i); // want = prod(diag u) = det(l*u), since det(l) = 1
    IntMat m(n, n);
    fmpz_mat_mul(m.raw(), l.raw(), u.raw()); // m = l * u
    std::uniform_int_distribution<long> row(0, n - 1);
    const int swaps = nswaps(rng_);
    for (int s = 0; s < swaps; ++s) {
      const long i = row(rng_), j = row(rng_);
      if (i == j)
        continue;
      fmpz_mat_swap_rows(m.raw(), nullptr, i, j); // swap rows i and j of m
      want = -want; // a row swap flips the sign of the determinant
    }
    EXPECT_EQ(Det(m), want) << "n=" << n << " m=\n" << m;
  }
}

// On the unrestricted random distribution: det is multiplicative, and vanishes
// exactly on the rank-deficient matrices (fmpz_mat_rank is a fraction-free LU,
// independent of FLINT's determinant).
TEST_F(LinalgRandom, DetMultiplicative) {
  for (int trial = 0; trial < 100; ++trial) {
    const long n = 1 + trial % 6;
    IntMat a = RandomMat(n, n, -9, 9);
    IntMat b = RandomMat(n, n, -9, 9);
    IntMat prod(n, n);
    fmpz_mat_mul(prod.raw(), a.raw(), b.raw()); // prod = a * b
    EXPECT_EQ(Det(prod), Det(a) * Det(b)) << "n=" << n;
    EXPECT_EQ(Det(a) == Int(0),
              fmpz_mat_rank(a.raw()) < n) // det=0 iff singular
        << "n=" << n << " a=\n"
        << a;
  }
}

// Plants a canonical HNF and checks HermiteBasis recovers it EXACTLY from a
// scrambled, redundant generating set of the same lattice. gens = mm * h0 with
// rowspan_Z(mm) = Z^r, so gens spans exactly h0's row lattice: mm stacks a
// random unimodular r x r block (which alone spans Z^r) on top of arbitrary
// rows (which can only stay inside Z^r). This pins the VALUE -- rank, pivot
// columns, positive pivots, reduction above the pivots -- not merely
// lattice-invariance.
TEST_F(LinalgRandom, HermiteBasisRecoversPlantedHnf) {
  std::uniform_int_distribution<int> extra(-3, 3);
  for (int trial = 0; trial < 60; ++trial) {
    const long c = 1 + trial % 5; // ambient width
    const long r =
        trial % (c + 1); // rank, 0..c (r = 0 exercises the empty case)
    IntMat h0 = RandomCanonicalHnf(r, c);
    // Self-check of the planting helper against FLINT's own notion of the form.
    ASSERT_TRUE(fmpz_mat_is_in_hnf(h0.raw())) << "planted h0 not in HNF:\n"
                                              << h0;
    const long m = r + trial % 3; // r..r+2 generators (redundant when m > r)
    IntMat mm(m, r);
    IntMat un = RandomUnimodular(r, 8);
    for (long i = 0; i < r; ++i)
      mm.SetRow(i, un.RowVec(i));
    for (long i = r; i < m; ++i)
      for (long j = 0; j < r; ++j)
        mm.Set(i, j, static_cast<long>(extra(rng_)));
    IntMat gens(m, c);
    fmpz_mat_mul(gens.raw(), mm.raw(), h0.raw()); // gens = mm * h0
    if (m > 1) {                                  // row order must not matter
      std::uniform_int_distribution<long> row(0, m - 1);
      for (int s = 0; s < 4; ++s)
        // swap two random rows of gens
        fmpz_mat_swap_rows(gens.raw(), nullptr, row(rng_), row(rng_));
    }
    EXPECT_EQ(HermiteBasis(gens), h0) << "r=" << r << " c=" << c << " gens=\n"
                                      << gens;
  }
}

// On arbitrary random generators (the old differential test's distribution):
// the output has the canonical HNF shape with no zero rows and the right rank,
// and -- the real content -- depends only on the LATTICE, not on the generating
// set. fmpz_mat_is_in_hnf is FLINT's own predicate for the form fmpz_mat_hnf
// documents; fmpz_mat_rank is a fraction-free LU. linalg.cc calls neither.
TEST_F(LinalgRandom, HermiteBasisCanonicalAndLatticeOnly) {
  for (int trial = 0; trial < 60; ++trial) {
    const long r = 1 + trial % 5;
    const long c = 1 + (trial / 5) % 5;
    IntMat gens = RandomMat(r, c, -5, 5);
    IntMat h = HermiteBasis(gens);
    ASSERT_EQ(h.Cols(), c) << "the ambient width must survive, even at 0 rows";
    EXPECT_TRUE(fmpz_mat_is_in_hnf(h.raw())) << "not in canonical HNF:\n" << h;
    for (long i = 0; i < h.Rows(); ++i)
      EXPECT_FALSE(h.IsZeroRow(i)) << "zero row " << i << " not trimmed:\n"
                                   << h;
    EXPECT_EQ(h.Rows(), fmpz_mat_rank(gens.raw())) << "gens=\n" << gens;
    EXPECT_EQ(HermiteBasis(h), h) << "not idempotent: h is not canonical";
    // Same lattice, different generators: a unimodular row transform, and a
    // reversal plus a duplicated row, must both leave the answer untouched.
    IntMat u = RandomUnimodular(r, 6);
    IntMat ug(r, c);
    fmpz_mat_mul(ug.raw(), u.raw(), gens.raw()); // ug = u * gens (same lattice)
    EXPECT_EQ(HermiteBasis(ug), h)
        << "changed under a unimodular row transform";
    IntMat dup(r + 1, c);
    for (long i = 0; i < r; ++i)
      dup.SetRow(i, gens.RowVec(r - 1 - i)); // rows reversed ...
    dup.SetRow(r, gens.RowVec(0));           // ... plus a duplicate
    EXPECT_EQ(HermiteBasis(dup), h) << "changed under shuffle + duplication";
  }
}

// The full characterization of IntegerKernel(A), with no linalg function in the
// oracle: the returned rows (a) annihilate every row of A, (b) number
// n - rank(A), and (c) span a saturated sublattice of Z^n. A saturated
// sublattice of the (saturated) kernel lattice having the kernel's full rank IS
// the kernel lattice, so (a)+(b)+(c) pin the answer exactly.
TEST_F(LinalgRandom, IntegerKernelIsTheFullKernelLattice) {
  for (int trial = 0; trial < 60; ++trial) {
    const long m = 1 + trial % 4;
    const long n = 1 + (trial / 4) % 5;
    IntMat A = RandomMat(m, n, -4, 4);
    IntMat ker = IntegerKernel(A);
    ASSERT_EQ(ker.Cols(), n)
        << "the kernel lives in Z^n even when it is trivial";
    for (long i = 0; i < ker.Rows(); ++i) // (a)
      for (long j = 0; j < m; ++j)
        EXPECT_EQ(Dot(ker.RowVec(i), A.RowVec(j)), Int(0))
            << "kernel row " << i << " not orthogonal to A row " << j;
    const long rank = fmpz_mat_rank(A.raw()); // rank(A), via fraction-free LU
    EXPECT_EQ(ker.Rows(), n - rank) << "A=\n" << A; // (b)
    EXPECT_TRUE(IsSaturatedBasis(ker)) << "kernel not saturated:\n"
                                       << ker; // (c)
  }
}

// SaturateRowSpan must agree with the kernel-twice recipe (the saturation is
// unique, so the two bases span the same lattice), zero and rank-deficient
// inputs included.
TEST_F(LinalgRandom, SaturateRowSpanMatchesKernelTwice) {
  for (int trial = 0; trial < 100; ++trial) {
    int r = 1 + trial % 4;
    int c = 1 + (trial / 4) % 6;
    IntMat M = RandomMat(r, c, -5, 5);
    IntMat s1 = SaturateRowSpan(M);
    IntMat s2 = IntegerKernel(IntegerKernel(M));
    EXPECT_EQ(s1.Rows(), s2.Rows());
    EXPECT_EQ(HermiteBasis(s1), HermiteBasis(s2));
  }
}

// The boolean is pinned against HNF row-span membership (ground truth, see
// InIntegerRowSpan); the returned x is checked independently by x * A == t,
// which is all that can be asked of it -- x is not unique.
TEST_F(LinalgRandom, TrySolveIntegerLinear) {
  std::uniform_int_distribution<int> coin(0, 1);
  for (int trial = 0; trial < 100; ++trial) {
    const long n = 1 + trial % 4;
    const long k = 1 + (trial / 4) % 4;
    IntMat A = RandomMat(n, k, -4, 4);
    IntVec t(k);
    bool planted = false;
    if (coin(rng_)) {
      // Guaranteed solvable: t = y * A for a random integer y.
      IntMat y = RandomMat(1, n, -3, 3);
      IntMat prod(1, k);
      fmpz_mat_mul(prod.raw(), y.raw(), A.raw()); // prod = y * A
      t = prod.RowVec(0);
      planted = true;
    } else {
      t = RandomMat(1, k, -6, 6).RowVec(0);
    }
    IntVec x;
    const bool got = TrySolveIntegerLinear(A, t, &x);
    if (planted) {
      EXPECT_TRUE(got) << "planted t = y*A must solve; A=\n"
                       << A << "\nt=" << t;
    }
    EXPECT_EQ(got, InIntegerRowSpan(A, t)) << "A=\n" << A << "\nt=" << t;
    if (got) {
      EXPECT_EQ(x.size(), n);
      EXPECT_EQ(Apply(x, A), t) << "A=\n" << A << "\nt=" << t;
    }
  }
}

} // namespace
} // namespace antipode::linalg
