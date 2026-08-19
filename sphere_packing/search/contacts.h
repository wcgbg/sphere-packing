// Exact per-sphere contact counts of an antipode packing A(S), counted
// against the COMPLETE minimal shell of the ambient. Shared by
// kissing_scan_main, verify_main --check_kissing, and section_search_main
// --kissing.
//
// For beta > 0, a sphere of translate i touches a sphere of translate j != i
// iff some w in Lambda with pi_U(w) = s_j - s_i has |w|^2 = mu and
// |s_j - s_i|^2 = beta: the squared center distance is |w|^2 - |s_j - s_i|^2
// >= mu - beta with equality exactly then, and same-translate centers differ
// by an L vector of norm >= mu > mu - beta. So
//
//   N_i = sum_{j != i, |s_i - s_j|^2 = beta} #{ w minimal : pi_U(w) = s_j-s_i }
//
// and max_i N_i is the packing's kissing number -- a lower bound for the
// kissing number problem in dimension l.
//
// For beta = 0 (s = 1, the bare-section packing L) there are no pairs and the
// contact distance is mu itself: every sphere touches exactly the minimal
// vectors of L, i.e. the zero fiber #{ w minimal : pi_U(w) = 0 }.
//
// Counts are exact: pi_U(w) = d is tested as Dot(w, k_r) = Dot(d, k_r) for
// every K-row (equality of scaled inner products against a spanning set of
// U), in int64 arithmetic whose ranges MakeContactJob CHECKs up front. The
// scanned shell must be complete and sign-symmetric; ScanMinimalShell CHECKs
// the row count against the ambient's known kissing number and
// PerTranslateContacts CHECKs the +-d fiber symmetry.
#pragma once

#include "sphere_packing/base/exact.h"
#include "sphere_packing/search/shell_pool.h"

#include <vector>

namespace antipode::search {

// One unordered pair {s_i, s_j} of S-points and its minimal-preimage counts.
struct ContactPair {
  int i = 0;
  int j = 0;
  bool at_beta = false;      // |s_i - s_j|^2 == beta: a contact pair
  Rat d2;                    // |s_i - s_j|^2 (actual)
  std::vector<long> targets; // scaled Dot(s_i - s_j, k_r), r = 0..k-1
  long fiber_pos = 0;        // # minimal vectors with pi_U(w) = s_i - s_j
  long fiber_neg = 0;        // # minimal vectors with pi_U(w) = s_j - s_i
};

// One packing's counting state: its K rows (as int64 arrays for a fast dot
// against packed shell rows) and its list of pairs to count.
struct ContactJob {
  long s = 0; // |S| including the implicit origin
  Rat mu;
  Rat beta;
  std::vector<std::vector<long>> k_rows; // K rows, scaled integer coords
  std::vector<ContactPair> pairs;        // all s(s-1)/2 pairs; empty when s = 1
  long zero_fiber = 0;                   // # minimal vectors with pi_U(w) = 0
};

// Builds the counting job for one packing. `k_basis` is the saturated
// section basis (k x n, scaled integer coordinates), `s_points` the S-points
// in actual coordinates with the origin at index 0 (ClusterToSPoints order).
// CHECKs that every k_basis entry and every pair target fits the int64
// ranges the sweep relies on, and that beta = 0 iff s = 1.
ContactJob MakeContactJob(const IntMat &k_basis, const Int &scale,
                          const std::vector<RatVec> &s_points, const Rat &mu,
                          const Rat &beta);

// Sweeps the complete minimal shell (shell 0 of `pool`) once for all jobs.
// CHECK-fails unless the shell holds exactly `expected_rows` vectors (pass
// the ambient's known kissing number): a capped or partial shell would
// silently undercount, which is the one failure mode this API must not have.
void ScanMinimalShell(const ShellPool &pool, long expected_rows,
                      std::vector<ContactJob> &jobs);

// The same sweep over explicit minimal vectors (the Leech
// LeechMinimalVectors() path; the caller asserts completeness).
void ScanMinimalVectors(const std::vector<IntVec> &mins,
                        std::vector<ContactJob> &jobs);

// Per-sphere contact counts per translate of a scanned job, and the packing
// kissing number max_i N_i. CHECKs pos == neg on every pair (sign symmetry
// of a complete shell).
std::vector<long> PerTranslateContacts(const ContactJob &job);
long PackingKissingNumber(const ContactJob &job);

} // namespace antipode::search
