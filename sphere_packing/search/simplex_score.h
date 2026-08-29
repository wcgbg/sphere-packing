// Fast navigation-time scorer for the "simplex" antipode shape (Wang25
// theorem 2): in dims 43-47 every best-known packing takes S = {0} u {rows of
// a unimodular basis of the dual M = K*}. Instead of enumerating all dual
// points and running max-clique over them (MaximizeCluster), this scorer
// greedily searches unimodular images U A U^T of the integer dual Gram
// A = Adjugate(K) for a basis minimizing the cluster diameter, then scores
// norm-sorted prefixes of that basis.
//
// CONTRACT: the returned delta2 is an exact rational LOWER BOUND on the
// section's true maximum center density squared -- every scored prefix is a
// genuine antipode cluster (distinct nonzero dual points whose norms and
// pairwise squared distances are all <= beta < mu). A "beats delta^2
// record" comparison against it is therefore sound (kissing is never
// scored here); a miss is not conclusive. It is
// NOT the maximum: non-basis clusters (s != k+1, or basis-spanning but
// non-unimodular ones) are invisible here, so final re-scores and
// certification must keep using MaximizeCluster.
#pragma once

#include "sphere_packing/base/exact.h"

namespace antipode::search {

struct SimplexOptions {
  // Cap on accepted greedy moves per seed (each strictly decreases the
  // integer beta numerator, so the walk terminates without it; the cap
  // bounds worst-case junk sections). Fixpoint is the usual exit -- every
  // known optimum is reached within two moves.
  long max_moves = 64;
  // Also descend from a ReduceGramWithTransform(A) seed. The identity seed
  // always runs and usually wins (LLL pushes the dual basis toward
  // orthogonality, the opposite of the simplex shape); the reduced seed is a
  // supplementary start, skipped automatically when the reduction's
  // float-proxy preconditions cannot be guaranteed, or when k == 1.
  bool try_reduced_seed = true;
};

struct SimplexResult {
  long s = 1;     // best prefix size + implicit origin (1 = base packing L)
  Rat beta;       // diam^2 of the chosen cluster, actual; 0 when s == 1
  Rat delta2;     // s^2 * ((mu-beta)/4)^l / det(K) -- exact lower bound
  IntMat cluster; // (s-1) x k integer dual coordinates (engine convention)
  bool used_reduced_seed = false; // diagnostics: the reduced seed won
};

// k_gram: actual (unscaled) integral positive-definite Gram of the saturated
// section (see linalg::ActualGram); mu: ambient minimal norm; l = n - k.
// CHECK-fails only on library misuse (non-square or singular k_gram) -- never
// on a pathological but genuine section Gram. Deterministic: no RNG, fixed
// scan orders, exact-integer tie-breaks.
SimplexResult SimplexScore(const IntMat &k_gram, const Rat &mu, int l,
                           const SimplexOptions &opts = {});

} // namespace antipode::search
