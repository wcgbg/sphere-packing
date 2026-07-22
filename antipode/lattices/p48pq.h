// The 48-dimensional even unimodular lattices P48p and P48q, built from a
// self-dual ternary [48,24,15] code C.
//
// Construction A gives the ODD unimodular lattice Lambda0 = { x in Z^48 :
// x mod 3 in C } / sqrt(3) (minimal norm 3). P48 is the even 2-neighbour of
// Lambda0 with minimal norm 6. To keep the glue vector chi/2 integral, P48 is
// stored in units 1/(2 sqrt 3): a stored integer vector y represents the actual
// vector y / (2 sqrt 3), so <x,y>_actual = Dot(x,y) / 12.
#pragma once

#include "antipode/base/exact.h"
#include "antipode/lattices/ternary_codes.h"

#include <string>

namespace antipode {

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

} // namespace antipode
