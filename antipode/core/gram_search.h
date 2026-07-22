// Realizing a prescribed section of a lattice from its Gram matrix.
//
// The antipode sections of this paper are specified only by the Gram matrix K
// of a k-dimensional cross-section of the base lattice (Leech or P48). This
// module searches a pool of lattice vectors for k of them whose mutual Gram
// matrix equals K and which span a saturated sublattice (so their span meets
// the lattice in exactly that sublattice, i.e. they are a genuine
// cross-section). Everything is exact integer arithmetic in scaled coordinates.
#pragma once

#include "antipode/base/exact.h"

#include <vector>

namespace antipode {

struct SectionSearchOptions {
  // Bounds how many pool vectors are tried as the first row (0 = no bound);
  // the base lattice's automorphism group often makes the first row's choice
  // immaterial, so a small bound suffices.
  size_t max_start = 0;

  // M9: when a k-tuple matches the target Gram but is NOT saturated, return
  // the saturation K = Lambda cap span(tuple) instead of rejecting the tuple.
  // The saturation is a strictly finer section of the same span, so det(K)
  // strictly divides det(target) -- for a minimum-determinant search this is
  // a strictly better find, never a miss. The returned rows then do NOT have
  // the target Gram; the caller must recompute it.
  bool saturate_hits = false;

  // When non-null, set iff the returned hit needed saturation (i.e. the raw
  // tuple was unsaturated and saturate_hits replaced it).
  bool *was_saturated = nullptr;
};

// Searches `pool` for k vectors whose pairwise Gram matrix (scaled integer dot
// products) equals `target` and which form a saturated sublattice of
// Lattice(lambda_basis) -- i.e. equal Lambda intersect their own span. Returns
// the k vectors (ambient scaled-integer coordinates) as rows, or an empty
// matrix if the pool contains no such configuration. `target` must be a k x k
// symmetric matrix whose diagonal entries are the (scaled) squared norms of the
// pool vectors. `max_start` bounds how many pool vectors are tried as the first
// row (0 = no bound); the base lattice's automorphism group often makes the
// first row's choice immaterial, so a small bound suffices.
IntMat FindSectionInPool(const std::vector<IntVec> &pool, const IntMat &target,
                         const IntMat &lambda_basis, size_t max_start = 0);

// As above with options; the 4-arg form is FindSectionInPool(pool, target,
// lambda_basis, {max_start}). See SectionSearchOptions for saturate-hits mode.
IntMat FindSectionInPool(const std::vector<IntVec> &pool, const IntMat &target,
                         const IntMat &lambda_basis,
                         const SectionSearchOptions &opts);

// True iff the rows of `vecs` span a saturated sublattice of
// Lattice(lambda_basis), i.e. Lambda cap span(vecs) equals the row lattice.
// lam_inv = InverseRat(lambda_basis), precomputed by the caller (one inverse
// per ambient, not per tuple). This is the content check -- the only
// affordable saturation test in dim 48 (see CLAUDE.md).
bool IsSaturatedSection(const IntMat &vecs, const RatMat &lam_inv);

// The saturation Lambda cap span(tuple): rank(tuple) rows in ambient scaled
// coordinates. CHECK-fails if a tuple row is not a lattice vector.
IntMat SaturateTuple(const IntMat &tuple, const IntMat &lambda_basis);

// Finds a single vector v0 + v1 (v0, v1 in `pool`) of squared norm exactly
// `target_norm2` (scaled). Used to realize the 1x1 sections whose vector has
// norm above the pool's minimal norm (Leech norm 6, P48 norm 8): such a sum is
// automatically primitive, hence a saturated 1-dimensional section. Returns an
// empty vector if no pair works.
IntVec FindSumVector(const std::vector<IntVec> &pool, const Int &target_norm2);

} // namespace antipode
