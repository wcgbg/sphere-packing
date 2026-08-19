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

} // namespace antipode::lattices
