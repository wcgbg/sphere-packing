#include "sphere_packing/core/realize_section.h"

#include "sphere_packing/linalg/linalg.h"
#include "sphere_packing/linalg/saturation.h"

#include "absl/log/check.h"

#include <algorithm>
#include <utility>

namespace antipode::core {

namespace {

// Backtracking search. `chosen` holds pool indices for rows 0..level-1, each
// consistent with `target`. Returns true (and fills `*result`) once a saturated
// completion is found -- or, in saturate-hits mode, any completion (an
// unsaturated one is replaced by its saturation; see RealizeOptions).
bool Search(const std::vector<IntVec> &pool, const IntMat &target,
            const IntMat &lambda_basis, const RatMat &lam_inv, int k,
            const RealizeOptions &opts, std::vector<int> *chosen,
            IntMat *result) {
  const int level = chosen->size();
  const size_t max_start = opts.max_start;
  if (level == k) {
    std::vector<IntVec> rows;
    rows.reserve(k);
    for (int idx : *chosen)
      rows.push_back(pool[idx]);
    IntMat vecs = IntMat::FromRows(rows);
    if (linalg::IsSaturatedSection(vecs, lam_inv)) {
      *result = std::move(vecs);
      return true;
    }
    if (!opts.saturate_hits)
      return false;
    *result = linalg::SaturateSection(lambda_basis, vecs);
    if (opts.was_saturated != nullptr)
      *opts.was_saturated = true;
    return true;
  }

  const int pool_n = pool.size();
  const int start_bound =
      (level == 0 && max_start > 0)
          ? std::min<int>(pool_n, static_cast<int>(max_start))
          : pool_n;
  for (int idx = 0; idx < start_bound; ++idx) {
    // Row `level` must have the prescribed inner products with earlier rows.
    // (The diagonal norm target(level, level) is guaranteed by the caller's
    // uniform-norm pool, so it needs no per-candidate check.)
    bool ok = true;
    for (int j = 0; j < level; ++j)
      if (Dot(pool[idx], pool[(*chosen)[j]]) != target(level, j)) {
        ok = false;
        break;
      }
    if (!ok)
      continue;
    chosen->push_back(idx);
    if (Search(pool, target, lambda_basis, lam_inv, k, opts, chosen, result))
      return true;
    chosen->pop_back();
  }
  return false;
}

} // namespace

IntMat FindSectionInPool(const std::vector<IntVec> &pool, const IntMat &target,
                         const IntMat &lambda_basis, size_t max_start) {
  RealizeOptions opts;
  opts.max_start = max_start;
  return FindSectionInPool(pool, target, lambda_basis, opts);
}

IntMat FindSectionInPool(const std::vector<IntVec> &pool, const IntMat &target,
                         const IntMat &lambda_basis,
                         const RealizeOptions &opts) {
  const long k = target.Rows();
  CHECK_GT(k, 0);
  CHECK(!pool.empty());
  if (opts.was_saturated != nullptr)
    *opts.was_saturated = false;
  // This search assumes a uniform-norm pool: every pool vector's squared norm
  // equals every diagonal entry of the target Gram matrix.
  const Int norm0 = Norm2(pool[0]);
  for (long i = 0; i < k; ++i)
    CHECK_EQ(target(i, i), norm0)
        << "target diagonal must equal the pool's squared norm";

  const RatMat lam_inv = linalg::RationalInverse(lambda_basis);
  std::vector<int> chosen;
  chosen.reserve(k);
  IntMat result;
  if (Search(pool, target, lambda_basis, lam_inv, k, opts, &chosen, &result))
    return result;
  return {};
}

IntVec FindPairSum(const std::vector<IntVec> &pool, const Int &target_norm2) {
  CHECK(!pool.empty());
  const Int mu = Norm2(pool[0]);
  const Int ip2 = target_norm2 - 2 * mu;
  CHECK(ip2 % 2 == 0) << "target norm not reachable as a sum of two pool "
                         "vectors of equal norm";
  const Int ip = ip2 / 2;
  // Fix the first summand as pool[0] and look for a partner at inner product
  // ip; for the minimal-vector pools used here such a partner is abundant.
  for (size_t j = 0; j < pool.size(); ++j) {
    if (Dot(pool[0], pool[j]) != ip)
      continue;
    IntVec sum(pool[0].size());
    _fmpz_vec_add(sum.data(), pool[0].data(), pool[j].data(),
                  sum.size()); // sum = pool[0] + pool[j]
    if (Norm2(sum) == target_norm2)
      return sum;
  }
  return {};
}

} // namespace antipode::core
