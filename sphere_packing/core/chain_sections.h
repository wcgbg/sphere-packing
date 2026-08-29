// The chain of cross-sections of Section 3 of the paper:
//
//     sqrt(3)E6 = K6 < K7 < K8 < K9 < K10,
//     det K = 2187, 4374, 6561, 21870, 54675,
//
// whose orthogonal complements are the packings in dimensions 42, 41, 40, 39
// and 38. This module owns the closed-form half: the seed of Section 3.1 and
// the sections K6, K7, K8 that are read straight off it.
//
// The seed is Nebe 2013, Prop. 4.8: an order-3 automorphism sigma of P48p has
// fixed lattice F = sqrt(3)(E8 + E8), so the Bourbaki simple-root prefixes
// E6 < E7 < E8 of one E8 factor are primitive sections. Nebe gives no
// coordinates, so the sections are REALIZED here, never transcribed: sigma is
// the Pless code's own PSL2(23) element x -> -1/(x+1) acting on P48p's
// coordinate frame (lattices::PlessOrder3Automorphism), F = P48p cap
// Fix(sigma) is computed exactly (linalg::FixedSublattice), its 480 minimal
// vectors are split into the two E8 root systems, and the E8 basis is found
// among them by FindSectionInPool against 3*Cartan(E8). Everything is
// re-CHECKed on every run: det F = 3^16, the 240 + 240 split, every section
// Gram, and (via BuildPacking) saturation, det L = det K, and the density.
//
// The same construction works in P48q -- the extended QR code's PSL2(47)
// element x -> -1/(x+1) (lattices::QrOrder3Automorphism) has a fixed lattice
// of the same type -- and in P48n, where the catalogue automorphism
// lattices::P48nOrder3Automorphism (an element of SL2(13) o SL2(5)) does too;
// every function here accepts these three ambients. P48m has no such
// automorphism: its order-3 elements are fixed-point free.
//
// K9 and K10 are NOT here. They are found by sweeping the ambient's complete
// minimal shell (search/shell_pool, cli/section_extension_main), and `core`
// must not depend on `search`. cli/chain_main assembles the full chain from
// both halves and calls CheckChainNesting on the result.
#pragma once

#include "sphere_packing/base/exact.h"
#include "sphere_packing/core/packing.h"
#include "sphere_packing/lattices/p48pq.h"

#include <string>
#include <vector>

namespace antipode::core {

// ---------------------------------------------------------------------------
// The seed (Section 3.1)
// ---------------------------------------------------------------------------

// F = P48 cap Fix(sigma), 16 x 48 in the ambient's coordinates, LLL-reduced,
// for sigma the ambient's order-3 automorphism (PlessOrder3Automorphism for
// P48p, QrOrder3Automorphism for P48q, P48nOrder3Automorphism for P48n;
// CHECK-fails for P48m).
// CHECKs rank 16, actual Gram integral and divisible by 3, and det(actual
// Gram) = 3^16 -- i.e. F/sqrt(3) is even unimodular of rank 16.
IntMat SeedFixedLattice(const lattices::P48Lattice &p48);

// The 480 norm-6 vectors of F (both signs, ambient coordinates in units of
// 1/sqrt(scale)), split by orthogonality into the two E8 root systems of
// 240; `a` is the component of the first enumerated root. CHECK-fails if the
// roots form a single component of 480 (that would be sqrt(3)D16+, the fixed
// lattice in P48p's min-4 neighbour) or anything else.
struct SeedRoots {
  std::vector<IntVec> a, b;
};
SeedRoots SeedE8E8Roots(const IntMat &fixed, const Int &scale);

// Everything K6, K7, K8 are cut from, computed once per ambient: the fixed
// lattice, its root split, and the 8 x 48 basis realizing 3 * Cartan(E8)
// inside component `a`, rows in Bourbaki order.
struct ChainSeed {
  IntMat fixed;
  SeedRoots roots;
  IntMat e8_basis;
};
ChainSeed BuildChainSeed(const lattices::P48Lattice &p48);

// ---------------------------------------------------------------------------
// The chain (Section 3.3)
// ---------------------------------------------------------------------------

// The chain's determinants, k = 6..10: 2187, 4374, 6561, 21870, 54675. Each
// is the smallest determinant of a rank-k cross-section containing the one
// before it (Theorem 4), so this table is the paper's claim in code: a chain
// assembled by search must match it.
Int ChainDet(int k);

// The actual (min-norm-6) Gram of K_k for k = 6..8: 3 * Cartan(E_k) in
// Bourbaki order, so each is the leading block of the next. Not defined for
// k = 9, 10: those Grams are outputs of the extension search, not targets.
IntMat ChainGram(int k);

// Rows 0..k-1 of the seed's E8 basis, k = 6..8. Row prefixes by construction,
// which is why K6 < K7 < K8 needs no separate proof.
IntMat ChainBasis(const ChainSeed &seed, int k);

// CHECKs that `basis` (k x 48, k = 6..10, ambient coordinates) really is a
// chain: every row prefix of rank 6..k is a lattice of the determinant
// ChainDet says it should have. This is what makes K9 < K10 structural rather
// than something a reader must re-derive from two certificates -- the
// certified K9 and K10 bases produced by the old two-binary split are NOT
// nested, though the mathematics behind them is sound.
void CheckChainNesting(const IntMat &basis, const Int &scale);

// "E6"|"K6" -> 6, ... , "E8"|"K8" -> 8, "K9" -> 9, "K10" -> 10, 0 otherwise.
int ChainRank(const std::string &name);

// The bare sections K6, K7, K8 as packings in dimensions 42, 41, 40. Names
// "<ambient>-chain-K6-dim42", "-K7-dim41", "-K8-dim40".
std::vector<PackingSpec> MakeChainSections(const lattices::P48Lattice &p48,
                                           const ChainSeed &seed);
std::vector<PackingSpec> MakeChainSections(const lattices::P48Lattice &p48);

// m times the Cartan Gram of E_k, k = 6..8, in Bourbaki order: the actual
// Gram of sqrt(m)E_k, minimal norm 2m. FloorTargetGram is the m = 3 case --
// the unique minimum-determinant rank-k lattice of minimal norm 6
// (determinants 2187, 4374, 6561), hence the Hermite-bound floor a rank-k
// cross-section of a minimum-6 ambient can reach, and the target the seed's
// E8 basis is realized against.
IntMat EnScaledGram(int k, long m);
IntMat FloorTargetGram(int k);

} // namespace antipode::core
