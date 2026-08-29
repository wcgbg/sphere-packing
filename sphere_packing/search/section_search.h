// Stochastic search for dense cross-sections:
// parallel simulated-annealing / basin-hopping chains
// over k-tuples of ambient lattice vectors.
//
// State: k ambient vectors spanning a rank-k subspace U. Every move is
// repaired to the canonical form of the section it spans: saturate
// (K = Lambda cap U, kernel twice -- the #1 correctness risk is handled
// before scoring, not after), LLL-reduce, and score the actual Gram. Scores
// are memoized in a bounded concurrent map keyed on the exact reduced Gram
// entries -- no lossy hashing, so a collision can never return the wrong
// score (spec pitfall 7); an unreduced duplicate or an evicted entry at
// worst recomputes.
//
// Moves: replace one v_i by a pool vector (shell-biased: mixed norms, the
// Wang25 lesson), or perturb v_i <- +-v_i +- u for a random minimal vector u.
// Acceptance is simulated annealing on log delta^2 with geometric cooling and
// restart on stagnation. Navigation scoring uses the cheap exact simplex
// scorer (SimplexScore: unimodular dual-basis greedy + prefix fallback,
// tuned for the s = k+1 simplex shape of every dim 43-47 delta^2 record); every
// nav score is an exact rational lower bound for its section, and the distinct
// best sections are re-scored by the full cluster engine without truncation
// before anything is reported. Doubles decide only annealing acceptance --
// never a delta^2 record claim. Chains run open-ended (chain 0, 1, 2, ... until
// RequestStop) unless chain_indices lists an exact set to run.
#pragma once

#include "sphere_packing/base/exact.h"
#include "sphere_packing/lattices/ambients.h"
#include "sphere_packing/search/shell_pool.h"

#include <cstdint>
#include <optional>
#include <vector>

namespace antipode::search {

struct SectionSearchOptions {
  int k = 3;         // section dimension; packing dimension is n - k
  long iters = 5000; // proposed moves per chain
  int32_t jobs = 0;  // worker threads running the chains; 0 = hw concurrency
  uint64_t seed = 1; // master seed; chain c uses (seed, c)

  // When non-empty, run exactly these chain indices (each keeps its
  // deterministic (seed, index) RNG stream and seeds[index % |seeds|] start)
  // instead of the open-ended chain sequence 0, 1, 2, ... The way to
  // replay a logged "@ seed = S, chain = C" find without paying for chains
  // 0..C-1, and how tests run a fixed finite batch. Caveat: sampled deeper
  // pool shells are rebuilt
  // nondeterministically per process (see BuildShellPool), so cross-process
  // replay is exact only up to the chain's first swap from a sampled shell.
  std::vector<int64_t> chain_indices;

  // Beta cap for the final re-score of the top sections (the engine defaults
  // to mu/2 when unset). Navigation needs no cap: SimplexScore's only cap is
  // beta < mu.
  std::optional<Rat> final_beta_cap;

  // Guards for the final re-score of the top sections: far more generous
  // than navigation (good sections have small duals, so these only defend
  // against a junk section that snuck into the top list), but still finite.
  // A find they truncate keeps truncated = true -- an exact lower bound.
  long final_max_points = 10000;
  long final_clique_nodes = 2000000;

  // Annealing schedule on log delta^2: temperature decays geometrically from t0
  // to t1 over the chain; restart from a fresh tuple after stagnation_restart
  // consecutive proposals without improving the chain's best.
  double t0 = 1.0;
  double t1 = 0.02;
  long stagnation_restart = 500;

  double p_swap = 0.6; // move mix: pool swap vs perturb

  // Per-shell sampling weights for swap moves (empty = uniform over shells).
  std::vector<double> shell_bias;

  // Optional seed sections (each k x n in ambient scaled coordinates, rank k;
  // e.g. published section bases). Chain c starts from seeds[c % |seeds|];
  // when empty every chain cold-starts from a random pool tuple. Restarts
  // always draw fresh random tuples.
  std::vector<IntMat> seeds;

  size_t top_keep = 32; // distinct sections kept for the final full re-score
  bool verbose = false; // one stderr line per chain + progress on new bests

  // Cap on resident score-memo entries across all chains (0 = no cap). The
  // memo is a pure cache: when full, the older generation is dropped and a
  // revisited section is simply re-evaluated (the top list dedups by exact
  // Gram key), so eviction can cost time, never a result. Unbounded is how
  // open-ended campaign runs died of OOM: one permanent heap entry per
  // distinct section ever evaluated -- gigabytes over a night.
  size_t memo_max_entries = 2'000'000;
};

// One distinct section found by the search, exactly scored.
struct ScoredSection {
  IntMat k_basis; // k x n, saturated and LLL-reduced, scaled coordinates
  IntMat k_gram;  // actual (unscaled) Gram of k_basis
  Rat delta2;     // exact engine score at the cap recorded below
  long s = 0;
  Rat beta;
  IntMat cluster; // (s-1) x k integer dual coordinates (engine convention,
                  // origin implicit); empty until the final re-score fills it
  Rat scored_beta_cap;    // the cap the score was computed under
  bool truncated = false; // score is a truncated lower bound, not the maximum
  bool beats_delta2_record = false;
  bool ties_delta2_record = false;
};

struct SectionSearchResult {
  int dim = 0;       // l = n - k
  Rat delta2_record; // the delta^2 record to beat (published_records;
                     // must be tabulated)

  // Top distinct sections, best delta^2 first, re-scored at final_beta_cap
  // with no truncation (exact maxima for those sections).
  std::vector<ScoredSection> top;

  // Search statistics.
  long evals = 0;      // engine calls (memo misses)
  long memo_hits = 0;  // proposals answered from the memo
  long proposals = 0;  // total proposed moves
  long degenerate = 0; // proposals rejected for rank loss
  long restarts = 0;
  double seconds = 0;
};

// Saturates the section spanned by the rows of `tuple` (rank r <= k rows of
// lattice vectors): returns an LLL-reduced basis of Lambda cap span(tuple) --
// r rows, ambient scaled coordinates. Computed by saturating the tuple's
// coefficient row span (linalg SaturateRowSpan; replaced the kernel-twice
// IntersectOrthogonal recipe in M6), shared by the annealing loop and its
// tests.
IntMat SaturatedSection(const IntMat &lambda_basis, const IntMat &tuple);

// Cooperative graceful-stop flag. RequestStop() (async-signal-safe: it only
// stores a lock-free atomic) asks a running RunSectionSearch to wind down --
// the annealing chains stop proposing and no further chains are launched, then
// the top list is exactly re-scored and returned as usual. A Ctrl-C handler in
// the CLI wires SIGINT to RequestStop(); tests and library callers can use it
// directly.
void RequestStop();
bool StopRequested();

// Runs the chains and returns the exactly re-scored top list. Thread-parallel
// (a fixed pool of hardware_concurrency worker threads, each pulling chain
// indices off a shared atomic counter); deterministic per (seed, chains,
// options) up to ordering of ties in the top list, and up to where a
// RequestStop() cut a run short. CHECK-fails if dimension n - k has no
// tabulated delta^2 record.
SectionSearchResult RunSectionSearch(const lattices::Ambient &ambient,
                                     const ShellPool &pool,
                                     const SectionSearchOptions &opts);

} // namespace antipode::search
