// The binary [24, 12, 8] extended Golay code C24, used to define the Leech
// lattice. Codewords are 24-bit words (bit i <-> coordinate i). The code is
// self-dual, so membership can be tested by orthogonality to the generators.
#pragma once

#include <cstdint>
#include <vector>

namespace antipode::lattices {

// The 12 generator rows of C24 (each a 24-bit word), in [I | A] form.
const std::vector<uint32_t> &GolayGenerators();

// All 4096 codewords of C24.
const std::vector<uint32_t> &GolayCodewords();

// True iff the 24-bit word is a Golay codeword. Uses self-duality: w is in C24
// iff it is orthogonal (mod 2) to every generator.
bool InGolay(uint32_t word);

} // namespace antipode::lattices
