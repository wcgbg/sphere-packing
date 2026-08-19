// Conway-Sloane 1982, Laminated Lattices, Corollary 8: the twelve cross-section
// packings of P48p in dimensions 47 down to 38 (two classes in each of
// dimensions 45 and 41), and the closed-form complement chain they come from.
//
// Nothing here is realized by search. Our BuildP48 is Leech-Sloane 1971's own
// construction of P48p, which is the frame the corollary cites, so the
// corollary's generators v_{+-i,+-j} = (+-3^2, 0^46) and v* = (-2, 1^14, 0^33)
// exist verbatim in these coordinates. P48p only: v* lives on a weight-15
// codeword of the Pless symmetry code.
//
// See cs96_sections.h for the citation-key convention.
#pragma once

#include "sphere_packing/core/packing.h"
#include "sphere_packing/lattices/p48pq.h"

#include <vector>

namespace antipode::core {

// The full chain as bare s = 1 constructions, dimensions 47, 46, 45 (A3),
// 45 (D3), 44, 43, 42, 41 (D7), 41 (S7), 40, 39, 38 -- in that order. Each
// Gram is re-verified against its computed Cor. 8 target on every run.
std::vector<PackingSpec> MakeCs82Cor8Sections(const lattices::P48Lattice &p48);

// The complement chain (Laminated Lattices, p. 604): actual (min-norm-6) Grams
// of the k-dimensional complements whose orthogonal sections in P48p are the
// corollary's dim 48-k packings. Computed from the paper-frame generators
// (actual inner product = dot/3), never transcribed. The overlapping ranges are
// the corollary's own alternates: A3 = D3 (one lattice, two bases) and
// "D7 or S7" (same det, distinct classes).
IntMat Cs82Cor8AnGram(int k); // sqrt(3) A_k in the chain basis
IntMat Cs82Cor8DnGram(int k); // sqrt(3) D_k; D3 is A3 in the fork basis
IntMat Cs82Cor8SnGram(int k); // S_k = <sqrt(3) D_{k-1}, v*>

// Explicit k-bases realizing those Grams in P48p's ambient coordinates -- the
// closed-form ls71-frame vectors MakeCs82Cor8Sections is built from.
// Gram(Cs82Cor8XnBasis(k)) == scale * Cs82Cor8XnGram(k). Domains: A 1..14,
// D 2..15, S 3..13 (the S chain must stay inside the codeword's
// 12-coordinate constant-sign block).
IntMat Cs82Cor8AnBasis(int k);
IntMat Cs82Cor8DnBasis(int k);
IntMat Cs82Cor8SnBasis(int k);

// The Hermite-bound floor targets: the actual Gram of sqrt(3) times E6, E7, E8
// for k = 6, 7, 8 (determinants 2187, 4374, 6561), the unique
// minimum-determinant k-dimensional lattices of minimal norm 6. Realizing one
// as a saturated section of a P48 ambient would set a dim 48-k record.
IntMat FloorTargetGram(int k);

} // namespace antipode::core
