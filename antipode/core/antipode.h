// The antipode construction (Conway-Sloane, Theorem 1) and its verification.
//
// Given a unimodular lattice Lambda (min norm mu) with an orthogonal split
// R^n = U + V, let K = Lambda ∩ U, L = Lambda ∩ V, M = pi_U(Lambda) = K*. For a
// set S = {u_0=0, u_1, ..., u_{s-1}} in M with pairwise squared distance <=
// beta, the packing A(S) = { pi_V(w) : w in Lambda, pi_U(w) in S } is a union
// of s translates of L with minimal squared distance >= mu - beta and center
// density
//   delta = s * rho^l / sqrt(det L),   rho = (1/2) sqrt(mu - beta).
//
// Everything is done in scaled integer coordinates: a stored integer vector a
// represents the actual vector a / sqrt(scale), so <x,y>_actual =
// Dot(a,b)/scale.
#pragma once

#include "antipode/base/exact.h"

#include <string>
#include <vector>

namespace antipode {

struct Construction {
  std::string name;
  IntMat lambda_basis; // n x n basis of Lambda, scaled integer coordinates
  Int scale;           // <x,y>_actual = Dot(x,y) / scale
  Rat mu;              // expected minimal norm of Lambda (actual)
  IntMat k_basis;      // rows span U (vectors of K, scaled integer coordinates)
  std::vector<RatVec> s_points; // u_i in ambient scaled coordinates; u_0 == 0
  Rat beta;                     // pairwise squared-distance bound on S (actual)
  Rat expected_det_l;           // paper's det L
  Factored expected_delta2;     // paper's center density squared

  // Optional kissing-number check (dims 20, 22): the caller supplies the
  // minimal vectors of Lambda; a neighbour of the base sphere is a minimal
  // vector whose U-projection is a nonzero point of S.
  const std::vector<IntVec> *lambda_min_vectors = nullptr;
  long expected_kissing = -1; // -1 => skip

  // When false, skip the (expensive in dim 48) direct check that Lambda has no
  // vector shorter than mu -- used for P48 sections, where BuildP48 already
  // established the minimal norm.
  bool check_min_norm = true;
};

struct Result {
  std::string name;
  int l = 0;         // dimension of the packing (rank of L)
  long s = 0;        // number of points in S
  Rat det_l;         // computed det L (actual)
  Factored delta2;   // computed center density squared
  double delta = 0;  // sqrt(delta2)
  long kissing = -1; // -1 if not computed
  Rat min_dist2;     // achieved minimal squared distance of A(S) (== mu-beta)

  IntMat l_basis;                 // basis of L in ambient scaled coordinates
  std::vector<RatVec> translates; // translate vectors t_i (t_0=0)

  // Comparison against the paper.
  bool det_l_matches = false;
  bool delta2_matches = false;
  bool kissing_matches = false; // true if not checked
  bool ok = false;              // all applicable checks passed
};

// Runs and verifies a construction. Hard structural invariants (L rank, S in M,
// distinct translates, minimal norm of Lambda) are CHECK-enforced; the
// quantitative comparisons against the paper are recorded in the Result.
Result RunConstruction(const Construction &c);

} // namespace antipode
