// The 48-dimensional even unimodular lattices P48p and P48q, built from a
// self-dual ternary [48,24,15] code C.
//
// PackingSpec A gives the ODD unimodular lattice Lambda0 = { x in Z^48 :
// x mod 3 in C } / sqrt(3) (minimal norm 3). P48 is the even 2-neighbour of
// Lambda0 with minimal norm 6. To keep the glue vector chi/2 integral, P48 is
// stored in units 1/(2 sqrt 3): a stored integer vector y represents the actual
// vector y / (2 sqrt 3), so <x,y>_actual = Dot(x,y) / 12.
#pragma once

#include "sphere_packing/base/exact.h"
#include "sphere_packing/lattices/ternary_codes.h"

#include <string>

namespace antipode::lattices {

struct P48Lattice {
  std::string name;    // "P48p" or "P48q"
  IntMat basis;        // 48 x 48, in units 1/(2 sqrt 3)
  Int scale = Int(12); // <x,y>_actual = Dot(x,y) / 12
};

// Builds the even unimodular min-6 lattice from a self-dual ternary code.
//
// Of the two even 2-neighbours of Lambda0, P48 is deterministically the one
// glued by chi/2 + (odd vector); the other always contains a norm-4 vector.
// Fast checks (even, unimodular, no norm-2 vector, exhibits a norm-6 vector in
// P48, and the other neighbour is confirmed shorter) always run. The full
// dim-48 rule-out that P48 itself has no norm-4 vector is expensive and only
// runs when prove_min_norm is set; otherwise min norm 6 rests on those fast
// checks plus Conway-Sloane (SPLAG p.195). name is used only for labelling.
P48Lattice BuildP48(const F3Matrix &code, const std::string &name,
                    bool prove_min_norm = false);

// Dimension of the P48 family (the twin of kLeechDim in leech.h).
constexpr int kP48Dim = 48;

// The P48 root-direction vector sqrt(3)(e_i +- e_j), i.e. 6(e_i +- e_j) in
// P48's units of 1/(2 sqrt 3): a norm-6 vector of the lattice. `sign` is +1 or
// -1. This is a property of P48's coordinate frame, not of any construction,
// which is why it lives here rather than in either catalogue module that
// builds A/D chains out of it.
IntVec P48RootVector(int i, int j, int sign);

// The signed permutation matrix of a monomial map on the 48 coordinates, for
// the row-vector action x -> x * M (so (x M)[perm[i]] = sign[perm[i]] x[i]):
// M[i][perm[i]] = sign[perm[i]], zero elsewhere. For a monomial automorphism
// of the code (ternary_codes.h) this is an automorphism of P48 in its stored
// coordinates -- the input FixedSublattice needs.
IntMat MonomialMatrix(const MonomialMap &m);

} // namespace antipode::lattices
