// The cluster engine: the general-S maximizer of Conway-Sloane density over a
// fixed saturated section K (spec section 3.4).
//
// Given the actual (unscaled) integral even Gram matrix of a saturated
// cross-section K of a unimodular lattice Lambda, and the ambient minimal norm
// mu and base dimension l = n - k, the engine finds the antipode set
// S = {0} u {u_1, ..., u_{s-1}} in M = K* that maximizes the center density
//   delta^2 = s^2 * ((mu - beta)/4)^l / det(K),   beta = diam^2(S) < mu.
//
// It works in integer dual coordinates via the adjugate trick: with d = det K
// and A = adj(K), a point of M with integer dual coordinates y in Z^k has
// squared norm y^T A y / d and pairwise squared distance (y-z)^T A (y-z) / d,
// so every cluster condition is an integer comparison against d*beta. The
// engine enumerates the dual points within d*beta_cap, sweeps beta over the
// realized distance values, and for each takes a maximum clique (a cluster of
// diameter <= beta). Exact norms and comparisons certify every found cluster.
// Certifying the optimum also requires exact_enumeration and no truncation.
#pragma once

#include "sphere_packing/base/exact.h"

#include <optional>

namespace antipode::search {

struct ClusterOptions {
  // Use rational enumeration with exact integer coordinate bounds. Required
  // for an exhaustive optimality claim; default false keeps stochastic search
  // fast. A numerical run still returns a valid cluster and density lower
  // bound.
  bool exact_enumeration = false;
  // Upper bound on beta (actual, squared distance). Default mu/2 -- generous:
  // all known optima have beta <= 0.54 for mu=4 and <= 0.30 for mu=6. Raising
  // it toward mu (M1b retro pass) lets larger non-simplex clusters compete.
  std::optional<Rat> beta_cap;

  // If set, the engine reports whether the best delta^2 beats/ties this delta^2
  // record (compared exactly as rationals). Enables the delta2_record flags
  // below.
  std::optional<Factored> delta2_record;

  // A pure speedup for sweeps that only care whether a section reaches a
  // threshold. The engine may stop the beta sweep as soon as no larger beta can
  // reach the floor, skipping the dense large-beta graphs where max-clique is
  // most expensive. The returned delta^2 is then exact whenever it is >= floor,
  // and only a lower bound otherwise (the reported s/beta/cluster likewise).
  // Ties with the floor are preserved.
  std::optional<Rat> score_floor;

  // Cap on the number of dual points the engine scores (0 = unlimited). When
  // the enumeration up to beta_cap yields more, only the max_points of
  // smallest norm are kept and Result::truncated is set: the returned delta^2
  // is then a lower bound (a clique in the subset is still a cluster), not
  // the maximum. This bounds the O(|P|^2) distance matrix on the pathological
  // sections a stochastic search wades through; delta^2 record claims must
  // re-run without the cap.
  long max_points = 0;

  // Node budget shared by every max-clique search within one MaximizeCluster
  // call (0 = unlimited). Branch-and-bound is exponential on the dense graphs
  // junk sections produce; when the budget runs out the clique found so far
  // stands (still a genuine cluster -> the score is a lower bound), the beta
  // sweep stops, and Result::truncated is set. Exhaustive sweeps (k1/k2
  // proofs) must leave this unlimited.
  long max_clique_nodes = 0;
};

struct ClusterResult {
  long s = 0;       // |S| including the implicit origin (>= 1)
  Rat beta;         // diam^2(S), actual
  Rat delta2;       // exact center density squared (any primes)
  double delta = 0; // sqrt(delta2), display only
  IntMat cluster;   // (s-1) x k integer dual coordinates y_i (origin implicit)

  bool has_delta2_record = false;
  bool beats_delta2_record = false;
  bool ties_delta2_record = false;
  // Set when max_points truncated the dual point set or max_clique_nodes
  // stopped a clique search; delta2 is then a lower bound on the section's
  // true maximum, not necessarily the maximum itself.
  bool truncated = false;
  // True only when exact enumeration and the clique sweep certify the optimum
  // throughout beta_cap. A score_floor is conservatively treated as
  // uncertified.
  bool certified = false;
};

// Maximizes delta^2 over antipode sets in M = K*. k_gram is the actual
// integral even Gram of the saturated section (see linalg::ActualGram); mu the
// ambient minimal norm; l = n - k the base-lattice dimension. Always returns a
// result (s >= 1; s = 1 is the trivial "no antipode" base packing L).
ClusterResult MaximizeCluster(const IntMat &k_gram, const Rat &mu, int l,
                              const ClusterOptions &opts = {});

} // namespace antipode::search
