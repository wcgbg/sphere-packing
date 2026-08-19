// Shared antipode geometry of a cross-section: the dual basis of M = K* inside
// U, the S-points that a cluster's integer dual coordinates denote, and the
// factory for the bare (s = 1) section PackingSpec.
//
// This is everything in the old constructions.cc that is not a catalogue of
// published packings. The certificate layer and both search entry points need
// it; none of them wants the catalogue that used to share the file.
#pragma once

#include "sphere_packing/base/exact.h"
#include "sphere_packing/core/packing.h"

#include <string>
#include <vector>

namespace antipode::core {

// The dual basis of K inside U, in ambient scaled coordinates: points m_i
// with <m_i, k_j>_actual = delta_ij. Row i is m_i. Used to reconstruct
// antipode sets from integer dual coordinates (certificates, cluster engine).
std::vector<RatVec> DualBasisRows(const IntMat &k_basis, const Int &scale);

// The antipode set S = {0} u { sum_j y_ij m_j } reconstructed from a cluster
// given as integer dual coordinates y (one row per nonzero point of S, as the
// cluster engine returns it), against the dual basis of k_basis.
std::vector<RatVec> ClusterToSPoints(const IntMat &k_basis, const Int &scale,
                                     const IntMat &cluster);

// The s = 1 construction: the packing is the plain complement section
// L = Lambda cap span(K)^perp itself, no antipode set (s_points = {0},
// beta = 0), so delta^2 = (mu/4)^l / det L. Setting expected_det_l to
// det(actual Gram of k_basis) makes BuildPacking's det L comparison the
// Thm-4 cross-check det L == det K (unimodular ambients only).
PackingSpec MakeBareSectionSpec(const std::string &name,
                                const IntMat &lambda_basis, const Int &scale,
                                const Rat &mu, IntMat k_basis,
                                const Rat &expected_det_l,
                                const Factored &expected_delta2,
                                bool check_min_norm);

} // namespace antipode::core
