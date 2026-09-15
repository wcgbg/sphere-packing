// ShellPool: ambient lattice vectors grouped into norm shells, for the
// stochastic section search.
//
// A pool holds short vectors of the ambient lattice in scaled integer
// coordinates, packed as int8 rows (a 196560-vector pool is not an IntVec)
// and grouped into norm shells. The annealing moves draw replacement vectors
// from the pool; sampling a shell first and then a vector inside it gives every
// shell equal weight regardless of size, which is the deliberate mixed-norm
// bias of the search (Wang25's lesson: suboptimal sections built from
// longer-than-minimal vectors are where the delta^2 records were).
//
// Shells above the minimal norm are populated by summing random pairs of
// minimal vectors with the one inner product that lands on the target norm
// (|v+w|^2 = 2 mu_s + 2<v,w>), the same trick FindPairSum uses for single
// vectors. This draws from the whole orbit rather than the biased prefix a
// limit-bounded enumeration would return. Pool vectors need not be primitive:
// the search saturates every tuple anyway.
#pragma once

#include "sphere_packing/base/exact.h"
#include "sphere_packing/lattices/ambients.h"

#include <cstdint>
#include <random>
#include <vector>

namespace antipode::search {

class ShellPool {
public:
  struct Shell {
    Int norm2;        // scaled squared norm shared by every vector in the shell
    size_t begin = 0; // index range [begin, end) in the pool
    size_t end = 0;
  };

  explicit ShellPool(int dim) : dim_(dim) {}

  int dim() const { return dim_; }
  size_t size() const { return coords_.size() / dim_; }
  const std::vector<Shell> &shells() const { return shells_; }

  // Unpacks vector i into scaled integer ambient coordinates.
  IntVec Get(size_t i) const;

  // The packed int8 row of vector i (dim() entries; cache I/O).
  const int8_t *PackedRow(size_t i) const { return coords_.data() + i * dim_; }

  // The shell holding vector i.
  const Shell &ShellOf(size_t i) const;

  // Uniform vector from a shell chosen with the given per-shell weights
  // (empty = every shell equally likely). CHECK-fails on an empty pool.
  size_t SampleIndex(std::mt19937_64 &rng,
                     const std::vector<double> &shell_weights = {}) const;

  // Opens a new shell of the given scaled norm; subsequent Add()s go to it.
  void BeginShell(const Int &norm2_scaled);

  // Appends a vector to the currently open shell. CHECK-fails if an entry
  // does not fit int8 or the scaled norm differs from the shell's. Does not
  // dedup (BuildShellPool dedups during sampling).
  void Add(const IntVec &v);

  // Fast append of an already-packed row (cache loads): same contract as
  // Add. The norm CHECK runs in int64 -- exact, since dim <= 48 entries of
  // |e| <= 127 bound the dot by 48 * 127^2 < 2^23.
  void AddPacked(const int8_t *row);

  // Reserves storage for `rows` more vectors (bulk loads).
  void Reserve(size_t rows);

  // Fisher-Yates shuffles the rows of one shell in place. Other shells and
  // all shell boundaries remain unchanged. The seed makes the permutation
  // reproducible; callers wanting a fresh order should supply a fresh seed.
  void ShuffleShell(size_t shell_index, uint64_t seed);

private:
  int dim_ = 0;
  std::vector<int8_t> coords_; // size() * dim_ entries, row-major
  std::vector<Shell> shells_;
};

struct ShellPoolOptions {
  // Actual (unscaled) squared norms of the shells to build, ascending. The
  // first must be the ambient's minimal norm mu. Defaults per ambient when
  // empty: Leech {4, 6, 8}; P48 {6, 8, 10}.
  std::vector<long> shell_norms;

  // Cap on the minimal shell. 0 = no cap: the COMPLETE shell -- Leech's
  // cached 196560 vectors, or for P48 the full enumerated shell (52,416,000
  // rows, 2.5 GB packed; the count is CHECKed against the ambient's known
  // minimal-shell size (its lattice kissing number, not a packing record) and
  // the packed shell is cached in cache_dir, which is where every later run
  // gets it -- see require_cache). Prefer the complete shell when memory
  // allows: a capped harvest is the biased prefix of the enumeration (clustered
  // around short combinations of the reduced basis), and tuples from a
  // clustered subset have skewed Gram statistics -- set a cap (e.g. 40000) only
  // for quick runs on small machines.
  size_t min_shell_cap = 0;

  // Cap on each sampled deeper shell.
  size_t cap_per_shell = 100000;

  uint64_t seed = 1; // RNG seed for the shell sampling

  // Attempted random pairs per requested vector before a deep shell is
  // declared exhausted (dedup empties small orbits before the cap).
  long attempts_per_vector = 400;

  // Directory for the on-disk minimal-shell cache ("" = no caching). Only a
  // COMPLETE enumerated shell is cached (the expensive part: the dim-48 tree
  // takes far longer than the sampled shells). Loads are verified: ambient
  // Gram hash, per-row exact norms, and the row count against the known
  // minimal-shell size (the ambient lattice's kissing number). The cache is a
  // performance artifact. Exact kissing counts additionally require membership
  // and distinctness validation with ValidateMinimalShell; verify_main
  // --kissing performs that validation before counting.
  std::string cache_dir;

  // The complete minimal shell must already sit in cache_dir: BuildShellPool
  // loads it, and CHECK-fails when it is absent instead of silently paying the
  // hours-long enumeration. Only build_pool_cache_main clears this -- it is
  // the one binary allowed to write the cache. Ignored for Leech, whose
  // minimal shell is built into the binary.
  bool require_cache = true;
};

// Path of `ambient_name`'s packed minimal-shell cache under `cache_dir`. The
// on-disk name is part of the cache contract; never rebuild it by hand.
std::string ShellCachePath(const std::string &cache_dir,
                           const std::string &ambient_name);

// Builds the pool for an ambient. The minimal shell comes from the cached
// minimal vectors (Leech) or, for P48, from the disk cache -- enumerating it
// takes hours and needs ShellPoolOptions::require_cache = false; deeper shells
// are sampled as sums of minimal-vector pairs. Every vector is CHECK-verified
// to have its shell's exact scaled norm.
ShellPool BuildShellPool(const lattices::Ambient &ambient,
                         const ShellPoolOptions &opts = {});

// On-disk cache of a complete minimal shell (exposed for tests and for the
// binaries that only sweep the shell; BuildShellPool calls these internally).
// Save writes the single shell of `pool` with the ambient's Gram hash. Load
// returns a pool of dimension `dim` holding the cached shell as its single
// shell. Every failure CHECK-fails: an unwritable or missing file, a stale or
// foreign header (wrong magic/hash/dim/norm/count), a bad row norm, a short
// read. A cache that no longer matches its ambient must be deleted by hand and
// rebuilt with build_pool_cache_main, never silently re-enumerated in place.
void SaveShellCache(const std::string &path, uint64_t basis_hash,
                    const ShellPool &pool);
ShellPool LoadShellCache(const std::string &path, uint64_t basis_hash,
                         const Int &norm2, long expected_rows, int dim);

// Certifies that pool is the complete minimal shell, conditional on the
// ambient's published minimum and num_minimal_vectors. Checks every norm,
// membership in the integer row span of basis, and pairwise distinctness.
// Membership is x*B^-1 integral, implemented by exact modular congruences;
// duplicate detection compares full rows, never hashes alone. Uses about
// 4*pool.size() extra bytes for a sorted index and does not reorder the pool.
// CHECK-fails on invalid input; threads parallelizes the membership checks.
void ValidateMinimalShell(const ShellPool &pool,
                          const lattices::Ambient &ambient);

} // namespace antipode::search
