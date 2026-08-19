// Self-dual ternary [48, 24, 15] codes used to build the 48-dimensional
// lattices P48p and P48q. A code is a 24x48 generator matrix over F3, entries
// in {0,1,2}.
#pragma once

#include <vector>

namespace antipode::lattices {

// A generator matrix over F3 (rows x cols, entries 0/1/2).
using F3Matrix = std::vector<std::vector<int>>;

// The Pless symmetry code C(23) = [48, 24, 15], self-dual over F3. Built as
// [I | S] with S a Paley conference matrix of order 24 reduced mod 3. Yields
// P48p.
F3Matrix PlessSymmetryCode();

// The extended ternary quadratic-residue code of length 48 = [48, 24, 15],
// self-dual over F3. Built from the length-47 cyclic QR code (generator
// polynomial = the degree-23 factor of x^47 - 1 over F3 with roots at the
// quadratic residues) plus an extension coordinate. Yields P48q.
F3Matrix ExtendedQrCode();

// True iff G generates a self-dual code over F3: it has F3-rank 24 and
// G G^T == 0 (mod 3).
bool IsSelfDualTernary(const F3Matrix &g);

// F3-rank of a matrix.
int F3Rank(F3Matrix m);

} // namespace antipode::lattices
