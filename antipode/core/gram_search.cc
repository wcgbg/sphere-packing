#include "antipode/core/gram_search.h"

#include "antipode/linalg/linalg.h"

#include "absl/log/check.h"

#include <algorithm>
#include <utility>

namespace antipode {

// True iff the rows of `vecs` span a saturated sublattice of Lattice(lambda),
// i.e. equal Lambda intersect their own span. Each vec's coordinates x in the
// Lambda basis are x = vec * lambda^{-1} (lam_inv precomputed once); the
// coordinates form a k x n integer matrix, and the rows span a saturated
// sublattice of Z^n exactly when their content (the gcd of the k x k minors,
// equivalently the covolume of the n x k coordinate columns in Z^k) is 1.
bool IsSaturatedSection(const IntMat &vecs, const RatMat &lam_inv) {
  const long k = vecs.Rows();
  const long n = lam_inv.Rows();
  RatMat vq(vecs); // k x vecs.Cols()
  RatMat coords(k, n);
  // coords = vecs * Lambda^{-1}
  fmpq_mat_mul(coords.raw(), vq.raw(), lam_inv.raw());
  IntMat coords_t(n, k); // n x k: column i = coords of vecs[i]
  bool integral = true;
  for (long i = 0; integral && i < k; ++i)
    for (long a = 0; a < n; ++a) {
      if (!fmpz_is_one(fmpq_denref(coords.Entry(i, a)))) { // denominator == 1 ?
        integral = false; // vec not in Lambda (never for pool vectors)
        break;
      }
      // coords_t(a,i) = numerator of coords(i,a) (denominator is 1)
      fmpz_set(coords_t.Entry(a, i), fmpq_numref(coords.Entry(i, a)));
    }
  return integral && Det(HermiteBasis(coords_t)) == Int(1);
}

// The saturation K = Lambda cap span(tuple), rank(tuple) rows in ambient
// scaled coordinates: express the tuple in Lambda coordinates (exact via the
// adjugate), saturate that integer row span, and map back. (The M6
// SectionSaturator recipe; reimplemented here because search/ is a higher
// layer than core/.)
IntMat SaturateTuple(const IntMat &tuple, const IntMat &lambda) {
  const long n = lambda.Rows();
  const IntMat adj = Adjugate(lambda);
  const Int det = Det(lambda);
  IntMat c(tuple.Rows(), n);
  // c = tuple * adj = det * coeffs
  fmpz_mat_mul(c.raw(), tuple.raw(), adj.raw());
  for (long i = 0; i < c.Rows(); ++i)
    for (long j = 0; j < n; ++j) {
      CHECK(fmpz_divisible(c.Entry(i, j), det.raw())) // det | c_ij ?
          << "SaturateTuple: tuple row not in the lattice";
      fmpz_divexact(c.Entry(i, j), c.Entry(i, j), det.raw()); // c_ij /= det
    }
  const IntMat sat_coeff = SaturateRowSpan(c);
  IntMat sat(sat_coeff.Rows(), n);
  fmpz_mat_mul(sat.raw(), sat_coeff.raw(), lambda.raw()); // back to ambient
  return sat;
}

namespace {

// Backtracking search. `chosen` holds pool indices for rows 0..level-1, each
// consistent with `target`. Returns true (and fills `*result`) once a saturated
// completion is found -- or, in saturate-hits mode, any completion (an
// unsaturated one is replaced by its saturation; see SectionSearchOptions).
bool Search(const std::vector<IntVec> &pool, const IntMat &target,
            const IntMat &lambda_basis, const RatMat &lam_inv, int k,
            const SectionSearchOptions &opts, std::vector<int> *chosen,
            IntMat *result) {
  const int level = chosen->size();
  const size_t max_start = opts.max_start;
  if (level == k) {
    std::vector<IntVec> rows;
    rows.reserve(k);
    for (int idx : *chosen)
      rows.push_back(pool[idx]);
    IntMat vecs = IntMat::FromRows(rows);
    if (IsSaturatedSection(vecs, lam_inv)) {
      *result = std::move(vecs);
      return true;
    }
    if (!opts.saturate_hits)
      return false;
    *result = SaturateTuple(vecs, lambda_basis);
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
  SectionSearchOptions opts;
  opts.max_start = max_start;
  return FindSectionInPool(pool, target, lambda_basis, opts);
}

IntMat FindSectionInPool(const std::vector<IntVec> &pool, const IntMat &target,
                         const IntMat &lambda_basis,
                         const SectionSearchOptions &opts) {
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

  const RatMat lam_inv = InverseRat(lambda_basis);
  std::vector<int> chosen;
  chosen.reserve(k);
  IntMat result;
  if (Search(pool, target, lambda_basis, lam_inv, k, opts, &chosen, &result))
    return result;
  return {};
}

IntVec FindSumVector(const std::vector<IntVec> &pool, const Int &target_norm2) {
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

} // namespace antipode
