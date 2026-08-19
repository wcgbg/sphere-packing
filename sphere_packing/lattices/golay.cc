#include "sphere_packing/lattices/golay.h"

namespace antipode::lattices {
namespace {

// The 12x12 matrix A of the standard symmetric generator [I | A] for the
// extended binary Golay code: a border row/column plus the circulant of
// quadratic residues mod 11. Verified by golay_test (self-dual, weight
// distribution 1, 759, 2576, 759, 1).
const int kA[12][12] = {
    {0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1}, {1, 1, 1, 0, 1, 1, 1, 0, 0, 0, 1, 0},
    {1, 1, 0, 1, 1, 1, 0, 0, 0, 1, 0, 1}, {1, 0, 1, 1, 1, 0, 0, 0, 1, 0, 1, 1},
    {1, 1, 1, 1, 0, 0, 0, 1, 0, 1, 1, 0}, {1, 1, 1, 0, 0, 0, 1, 0, 1, 1, 0, 1},
    {1, 1, 0, 0, 0, 1, 0, 1, 1, 0, 1, 1}, {1, 0, 0, 0, 1, 0, 1, 1, 0, 1, 1, 1},
    {1, 0, 0, 1, 0, 1, 1, 0, 1, 1, 1, 0}, {1, 0, 1, 0, 1, 1, 0, 1, 1, 1, 0, 0},
    {1, 1, 0, 1, 1, 0, 1, 1, 1, 0, 0, 0}, {1, 0, 1, 1, 0, 1, 1, 1, 0, 0, 0, 1},
};

std::vector<uint32_t> BuildGenerators() {
  std::vector<uint32_t> g(12, 0);
  for (int i = 0; i < 12; ++i) {
    g[i] |= (1u << i); // identity part, coordinates 0..11
    for (int j = 0; j < 12; ++j)
      if (kA[i][j])
        g[i] |= (1u << (12 + j)); // A part, coordinates 12..23
  }
  return g;
}

std::vector<uint32_t> BuildCodewords(const std::vector<uint32_t> &gens) {
  std::vector<uint32_t> words;
  words.reserve(4096);
  for (int mask = 0; mask < 4096; ++mask) {
    uint32_t w = 0;
    for (int i = 0; i < 12; ++i)
      if (mask & (1 << i))
        w ^= gens[i];
    words.push_back(w);
  }
  return words;
}

} // namespace

const std::vector<uint32_t> &GolayGenerators() {
  static const std::vector<uint32_t> g = BuildGenerators();
  return g;
}

const std::vector<uint32_t> &GolayCodewords() {
  static const std::vector<uint32_t> c = BuildCodewords(GolayGenerators());
  return c;
}

bool InGolay(uint32_t word) {
  for (uint32_t g : GolayGenerators())
    if (__builtin_parity(word & g))
      return false;
  return true;
}

} // namespace antipode::lattices
