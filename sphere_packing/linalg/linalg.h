// Exact integer linear algebra over lattices, in ambient scaled-integer
// coordinates. Everything here is exact, computed by FLINT on the
// fmpz_mat-backed IntMat/RatMat types (see exact.h). Each function below is
// one FLINT algorithm call; linalg_test pins them on random inputs against
// answers known by construction and against each other's distinct FLINT entry
// points.
#pragma once

#include "sphere_packing/base/exact.h"

namespace antipode::linalg {

// Gram matrix B * B^T (rows of B are the vectors).
IntMat Gram(const IntMat &B);

// The scaled/actual Gram pair. Lattices here are stored in scaled integer
// coordinates -- <x,y>_actual = Dot(x,y) / scale -- so a Gram matrix exists in
// two units and the two are constantly converted between.
//
//   ScaleGram(actual, scale)   actual units -> scaled units (always exact)
//   UnscaleGram(scaled, scale) scaled units -> actual units, CHECK-ing
//                              divisibility at the boundary
//   ActualGram(B, scale)       = UnscaleGram(Gram(B), scale), the common case
//
// The divisibility CHECK is load-bearing: a Gram that is not divisible by the
// scale means the rows do not form an integral lattice in actual units, and
// every density downstream would be computed against the wrong form.
IntMat ScaleGram(const IntMat &actual, const Int &scale);
IntMat UnscaleGram(const IntMat &scaled, const Int &scale);
IntMat ActualGram(const IntMat &B, const Int &scale);

// The quadratic form y^T G y (exact), G a symmetric integer matrix and y an
// integer vector of length G.Rows(). Evaluates dual-point norms y^T A y and
// pairwise (y-z)^T A (y-z). (The cluster engine used this too until M6 gave it
// the cached W = P*A formulation; lattice_ops is now the library caller.)
Int QuadForm(const IntMat &G, const IntVec &y);

// Exact determinant of a square integer matrix (FLINT multi-modular).
Int Det(const IntMat &a);

// Adjugate of a square nonsingular integer matrix: A * Adjugate(A) = det(A)*I.
// This is the integer form of the dual Gram used by the cluster engine
// ("adjugate trick"): with d = det K and A = Adjugate(K), a dual point with
// integer coordinates y has norm y^T A y / d.
IntMat Adjugate(const IntMat &a);

// Hermite Normal Form basis of the lattice spanned by the rows of `gens`
// (which may be redundant / rank-deficient): returns the r = rank(gens)
// nonzero rows of the canonical row HNF (upper echelon, positive pivots,
// entries above each pivot reduced). Column order is preserved.
IntMat HermiteBasis(const IntMat &gens);

// Basis of the saturation { x in Z^n : x in span_Q(rows of M) } of the row
// span of an m x n integer matrix M -- the smallest pure (saturated)
// sublattice of Z^n containing the rows, rank(M) rows. One HNF transform of
// M^T: with H = U M^T (U unimodular) and r = rank, M^T = U^{-1} H touches
// only the first r columns of U^{-1}, so those columns Q-span the row span --
// and, being columns of a unimodular matrix, they Z-span a saturated lattice.
// Cheaper than the kernel-of-kernel recipe when m << n (one n x m HNF plus a
// unimodular inverse instead of a second n x (n-m) HNF).
IntMat SaturateRowSpan(const IntMat &M);

// Basis of the integer kernel { v in Z^n : A v = 0 } of an m x n matrix A.
// The kernel is returned as a list of row vectors of length n and is the FULL
// kernel lattice (saturated / pure sublattice of Z^n, computed via the HNF
// unimodular transform), so mapping it through a lattice basis yields the
// full intersection, not a finite-index sublattice.
IntMat IntegerKernel(const IntMat &A);

// { x in Lattice(rows of B) : x . c = 0 for every row c of C }, returned as a
// basis in ambient coordinates. B rows are a basis of the lattice; C rows are
// ambient integer vectors. This computes lattice-meet-orthogonal-complement,
// used for both L = Lambda intersect V and K = Lambda intersect U.
IntMat IntersectOrthogonal(const IntMat &B, const IntMat &C);

// Basis of the fixed sublattice { x in Lattice(rows of B) : x * sigma == x }
// of an integer matrix sigma acting on row vectors that maps the lattice into
// itself (CHECK-fails otherwise). With T = CoordinatesInBasis(B, B*sigma), a
// vector c*B is fixed iff c*(T - I) = 0, so the fixed sublattice is
// IntegerKernel((T - I)^T) * B -- the FULL kernel lattice, hence saturated
// (Lambda cap Fix(sigma), not a finite-index sublattice). Returned in
// ambient coordinates, 0 x n when only the origin is fixed.
IntMat FixedSublattice(const IntMat &B, const IntMat &sigma);

// The same fixed sublattice for an automorphism given on COEFFICIENT rows:
// T is the integer matrix with B * sigma = T * B (row i of T = coordinates
// of the image of basis vector i), as catalogue automorphisms are published.
// Returns IntegerKernel((T - I)^T) * B, in ambient coordinates.
IntMat FixedSublatticeOfCoefficientMap(const IntMat &B, const IntMat &T);

// Rational inverse of a square nonsingular integer matrix (fmpq_mat_inv).
RatMat RationalInverse(const IntMat &G);

// Express each row of `vecs` as an integer combination of the rows of basis `B`
// (assumed a basis of a lattice containing every vec). Returns the coefficient
// matrix T with vecs[i] == sum_j T[i][j] * B[j]. CHECK-fails if some vec is not
// in the integer span of B.
IntMat CoordinatesInBasis(const IntMat &B, const IntMat &vecs);

// Solves x * A = t over the integers, where A is an (n x k) integer matrix
// (rows A[0..n)) and t is a length-k integer vector. On success sets *x (length
// n) with sum_a x[a] * A[a] == t and returns true; returns false when t is not
// in the integer row-span of A. Computed via the HNF transform H = U A
// (forward substitution over the pivots with exact divisibility checks), so it
// is exact and avoids coefficient explosion. Intended for A[a][j] = <B_a, k_j>:
// finding a lattice vector w = sum_a x[a] B_a with prescribed inner products
// <w, k_j> = t_j against a set of vectors k_j.
bool TrySolveIntegerLinear(const IntMat &A, const IntVec &t, IntVec *x);

} // namespace antipode::linalg
