// Saturation of a set of lattice vectors inside a lattice.
//
// Given a lattice Lambda (basis rows `lambda`) and a tuple of vectors of
// Lambda, the saturation is Lambda cap span_R(tuple): the smallest primitive
// sublattice containing the tuple's span. It is rank(tuple) rows in the same
// ambient scaled coordinates as `lambda`.
//
// This matters because the antipode construction requires K = Lambda cap U
// exactly, not a finite-index sublattice of it (CLAUDE.md calls saturation the
// #1 correctness risk). A tuple that generates a proper sublattice of its own
// saturation yields a larger det K and so a wrong -- and silently smaller --
// density.
//
// Method: express the tuple in Lambda coordinates (exact, via the adjugate),
// saturate that integer row span with SaturateRowSpan, map back. Everything
// here is pure integer linear algebra over the primitives already in this
// layer, which is why it lives in linalg rather than in core or search.
#pragma once

#include "sphere_packing/base/exact.h"

namespace antipode::linalg {

// Saturates repeatedly against one fixed lattice, caching the adjugate and
// determinant of `lambda` so each tuple costs one small matmul instead of a
// fresh dim-n adjugate. `lambda` is held by reference and must outlive this.
//
// TWO ENTRY POINTS, DELIBERATELY. They return bases of the SAME lattice, but
// not the same basis, and the difference is load-bearing:
//
//   Saturate()        the raw saturation. Its basis flows into a
//                     certificate's k_basis and from there into the matrices
//                     printed in the paper, so it must stay bit-stable.
//   SaturateReduced() additionally LLL-reduces. The stochastic search needs
//                     this: without it the coefficients explode over a long
//                     chain of proposals (CLAUDE.md).
//
// Do not collapse them into one. Adding LLL to Saturate() would silently
// change the published section bases; removing it from SaturateReduced()
// would reintroduce the coefficient blow-up.
class LatticeSaturator {
public:
  explicit LatticeSaturator(const IntMat &lambda);

  // Lambda cap span(tuple), rank(tuple) rows, ambient scaled coordinates.
  // CHECK-fails if a tuple row is not a vector of Lambda.
  IntMat Saturate(const IntMat &tuple) const;

  // The same lattice, returned in an LLL-reduced basis.
  IntMat SaturateReduced(const IntMat &tuple) const;

private:
  const IntMat &lambda_;
  IntMat adj_; // Adjugate(lambda): lambda^{-1} = adj / det
  Int det_;
};

// One-shot Saturate() for callers with no ambient to amortise over. No LLL.
IntMat SaturateSection(const IntMat &lambda, const IntMat &tuple);

// Is the row lattice of `vecs` already saturated in Lattice(lambda)? That is,
// does Lambda cap span(vecs) equal the row lattice itself? `lam_inv` is
// RationalInverse(lambda), precomputed by the caller (one inverse per ambient,
// not per tuple).
//
// This is the CONTENT check -- the gcd of the k x k minors of the coordinate
// matrix, computed as a covolume. In dim 48 it is the only affordable test:
// deciding it via IntersectOrthogonal took sections_test from 37 s to 181 s
// (CLAUDE.md).
bool IsSaturatedSection(const IntMat &vecs, const RatMat &lam_inv);

} // namespace antipode::linalg
