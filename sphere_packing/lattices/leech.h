// The Leech lattice Lambda_24 in scaled integer coordinates: a vector is stored
// as an integer 24-tuple a, representing the actual lattice vector a / sqrt(8).
// Thus <x,y>_actual = Dot(a,b)/8, the minimal norm is 4 (Dot = 32), and the
// lattice is unimodular (det of the actual Gram = 1).
#pragma once

#include "sphere_packing/base/exact.h"

namespace antipode::lattices {

constexpr int kLeechDim = 24;

// Membership test straight from the definition: all coordinates share a parity
// m; the set { i : a_i == m+2 (mod 4) } is a Golay codeword; and sum(a) == 4m
// (mod 8). Independent of LeechBasis (used to cross-check it).
bool InLeech(const IntVec &a);

// A 24x24 integer basis of Lambda_24, built as the exact integer solution
// lattice of the defining congruences.
const IntMat &LeechBasis();

// All 196560 minimal vectors (Dot == 32), in scaled integer coordinates.
const std::vector<IntVec> &LeechMinimalVectors();

// The simple-root basis of sqrt(2)E_m (m = 6, 7, 8) supported on a Golay
// octad -- the Leech counterpart of the P48 root vectors (p48pq.h) and of the
// order-3 fixed lattice's sqrt(3)E8 (core/chain_sections.h): the
// sublattice of Lambda_24 supported on the coordinates of an octad is
// sqrt(2)E8, of minimal norm 4 and determinant 2^8 = 256, the smallest
// determinant an 8-dimensional section of Lambda_24 can have. Rows are
// 4 * (Bourbaki simple root) placed on the octad, so the actual Gram is
// 2 * Cartan(E_m) and rows 0..5, 0..6 span sqrt(2)E6, sqrt(2)E7. Every row is
// CHECKed to lie in Lambda_24.
std::vector<IntVec> LeechSqrt2ERows(int m);

} // namespace antipode::lattices
