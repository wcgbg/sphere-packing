// Builders for the specific antipode constructions from the paper.
#pragma once

#include "antipode/core/antipode.h"
#include "antipode/lattices/p48pq.h"

#include <vector>

namespace antipode {

// The dual basis of K inside U, in ambient scaled coordinates: points m_i
// with <m_i, k_j>_actual = delta_ij. Row i is m_i. Used to reconstruct
// antipode sets from integer dual coordinates (certificates, cluster engine).
std::vector<RatVec> DualBasisRows(const IntMat &k_basis, const Int &scale);

// The antipode set S = {0} u { sum_j y_ij m_j } reconstructed from a cluster
// given as integer dual coordinates y (one row per nonzero point of S, as the
// cluster engine returns it), against the dual basis of k_basis.
std::vector<RatVec> ClusterToSPoints(const IntMat &k_basis, const Int &scale,
                                     const IntMat &cluster);

// Vardy's 20-dimensional packing V20 (Leech, K = sqrt(2) D4).
Construction MakeV20();

// The 22-dimensional packing V22 (Leech, K = sqrt(2) A2).
Construction MakeV22();

// The four packings in dimensions 47, 46, 45, 44 from sections of P48
// (K = sqrt(3) times A1, A2, A3, D4). Returned in that order.
std::vector<Construction> MakeP48Sections(const P48Lattice &p48);

// The new record packings of Chen-Hu-Li-Wang-Wu (arXiv:2505.02394) from
// suboptimal sections of the Leech lattice, in dimensions 23, 21, 20, 19
// (returned in that order). Each section's k-basis is realized at run time by
// searching the Leech minimal vectors for the paper's prescribed Gram matrix.
std::vector<Construction> MakeLeechSections();

// The new record packings of arXiv:2505.02394 from suboptimal sections of P48p,
// in dimensions 47, 45, 44 (returned in that order). The section vectors were
// harvested once (see p48_gram_search_test) and are re-verified on every run.
std::vector<Construction> MakeNewP48Sections(const P48Lattice &p48);

// M9a: the Conway-Sloane Cor. 8 baseline sections of P48p in dimensions 43,
// 42, 41 (D7), 41 (S7), 40, 39 (returned in that order) as bare s = 1
// packings -- the current records for dims 43..39. The bases were harvested
// once by `realize_gram_main --ambient=P48p --targets=builtin:cor8 --emit_cc`;
// each Gram is re-verified against its computed Cor. 8 target on every run.
std::vector<Construction> MakeCor8P48Sections(const P48Lattice &p48);

// M9: the s = 1 construction -- the packing is the plain complement section
// L = Lambda cap span(K)^perp itself, no antipode set (s_points = {0},
// beta = 0), so delta^2 = (mu/4)^l / det L. Setting expected_det_l to
// det(actual Gram of k_basis) makes RunConstruction's det L comparison the
// Thm-4 cross-check det L == det K (unimodular ambients only).
Construction MakeSectionConstruction(const std::string &name,
                                     const IntMat &lambda_basis,
                                     const Int &scale, const Rat &mu,
                                     IntMat k_basis, const Rat &expected_det_l,
                                     const Factored &expected_delta2,
                                     bool check_min_norm);

// M9: the Conway-Sloane 1982 Cor. 8 complement chain (Laminated Lattices,
// p. 604). The actual (min-norm-6) Gram of the k-dimensional complement whose
// orthogonal section in P48p holds the dim 48-k record: sqrt(3)D5, sqrt(3)D6,
// sqrt(3)D7, S8, S9 for k = 5..9, determinants 972, 2916, 8748, 23328, 61236.
// Computed from the paper-frame generators (v_{+-i,+-j} = (+-3^2, 0^46) and
// v* = (-2, 1^14, 0^33), actual inner product = dot/3), never transcribed.
IntMat Cor8ComplementGram(int k);

// The S7 alternate k = 7 complement from Cor. 8 ("D7 or S7"); same
// determinant 8748 as sqrt(3)D7 but a different isometry class.
IntMat Cor8S7Gram();

// M9: the Hermite-bound floor targets. The actual Gram of sqrt(3) times
// E6, E7, E8 for k = 6, 7, 8 (determinants 2187, 4374, 6561): the unique
// minimum-determinant k-dimensional lattices of minimal norm 6. Realizing one
// as a saturated section of a P48 ambient would set a dim 48-k record.
IntMat FloorTargetGram(int k);

// m times the E_k Cartan Gram (k = 6, 7, 8), i.e. sqrt(m)E_k with minimal
// norm 2m. FloorTargetGram(k) == EnScaledGram(k, 3); the Leech realization
// harness uses m = 2 (sqrt(2)E6/E7/E8, the proven densest 6/7/8-dim sections
// of the Leech lattice, dets 192, 256, 256).
IntMat EnScaledGram(int k, long m);

} // namespace antipode
