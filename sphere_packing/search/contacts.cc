#include "sphere_packing/search/contacts.h"

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <utility>

#include "absl/log/check.h"
#include "absl/log/log.h"

namespace antipode::search {
namespace {

// Bound on |k_basis entry| that keeps the sweep's int64 dot exact: shell
// coordinates are int8 (|e| <= 127) and dim <= 48, so
// |Dot(w, k_r)| <= 48 * 127 * 2^45 < 2^58.
constexpr long kMaxKEntry = 1L << 45;

// Counts one minimal vector against every pair of `job`, both signs, plus
// the zero fiber. `dots` holds the vector's scaled K inner products
// Dot(w, k_r) for r = 0..kr.size()-1.
void CountHits(const std::vector<long> &dots, ContactJob &job) {
  const size_t k = job.k_rows.size();
  bool zero = true;
  for (size_t r = 0; r < k; ++r)
    if (dots[r] != 0) {
      zero = false;
      break;
    }
  if (zero)
    ++job.zero_fiber;
  for (ContactPair &p : job.pairs) {
    bool eq = true, neg = true;
    for (size_t r = 0; r < k; ++r) {
      if (dots[r] != p.targets[r])
        eq = false;
      if (dots[r] != -p.targets[r])
        neg = false;
      if (!eq && !neg)
        break;
    }
    if (eq)
      ++p.fiber_pos;
    if (neg)
      ++p.fiber_neg;
  }
}

// Applies one ambient minimal vector (scaled integer coordinates fetched via
// `coord(d)`) to every job.
template <typename CoordFn>
void ApplyVector(CoordFn coord, int n, std::vector<ContactJob> &jobs,
                 std::vector<long> &dots) {
  for (ContactJob &job : jobs) {
    const size_t k = job.k_rows.size();
    for (size_t r = 0; r < k; ++r) {
      long acc = 0;
      const std::vector<long> &kv = job.k_rows[r];
      for (int d = 0; d < n; ++d)
        acc += coord(d) * kv[d]; // scaled <w, k_r>, exact int64
      dots[r] = acc;
    }
    CountHits(dots, job);
  }
}

// Scratch sized for the widest job, and the shared dimension of all jobs.
size_t MaxJobK(const std::vector<ContactJob> &jobs) {
  size_t k = 0;
  for (const ContactJob &job : jobs)
    k = std::max(k, job.k_rows.size());
  return k;
}

int JobDim(const std::vector<ContactJob> &jobs) {
  CHECK(!jobs.empty());
  const int n = static_cast<int>(jobs[0].k_rows.at(0).size());
  for (const ContactJob &job : jobs)
    for (const std::vector<long> &row : job.k_rows)
      CHECK_EQ(static_cast<int>(row.size()), n)
          << "jobs of mixed ambient dimension in one sweep";
  return n;
}

} // namespace

ContactJob MakeContactJob(const IntMat &k_basis, const Int &scale,
                          const std::vector<RatVec> &s_points, const Rat &mu,
                          const Rat &beta) {
  const long n = k_basis.Cols();
  const long k = k_basis.Rows();
  CHECK_GE(k, 1);
  CHECK(!s_points.empty());

  ContactJob job;
  job.s = static_cast<long>(s_points.size());
  job.mu = mu;
  job.beta = beta;
  // beta is diam^2(S): zero exactly when S is the single origin.
  CHECK_EQ(job.s == 1, beta == Rat(0))
      << "beta = 0 and s = 1 must coincide (beta " << beta.get_str() << ", s "
      << job.s << ")";

  std::vector<RatVec> k_rows;
  job.k_rows.assign(k, std::vector<long>(n));
  for (long r = 0; r < k; ++r) {
    const IntVec row = k_basis.RowVec(r);
    for (long d = 0; d < n; ++d) {
      // e = k_basis[r][d]: must fit int64 and stay under kMaxKEntry so the
      // sweep's dot accumulation cannot overflow (see kMaxKEntry).
      CHECK(fmpz_fits_si(row.at(d))) << "k_basis entry does not fit long";
      const long e = fmpz_get_si(row.at(d)); // e = k_basis[r][d]
      CHECK_LT(std::abs(e), kMaxKEntry) << "k_basis entry too large for sweep";
      job.k_rows[r][d] = e;
    }
    k_rows.push_back(ToRatVec(row));
  }

  for (long i = 0; i < job.s; ++i)
    for (long j = i + 1; j < job.s; ++j) {
      RatVec diff(n);
      for (long d = 0; d < n; ++d)
        fmpq_sub(diff.at(d), s_points[i].at(d),
                 s_points[j].at(d)); // diff = s_i - s_j
      ContactPair p;
      p.i = static_cast<int>(i);
      p.j = static_cast<int>(j);
      p.d2 = Dot(diff, diff) / scale; // actual squared distance
      p.at_beta = (p.d2 == beta);
      for (long r = 0; r < k; ++r) {
        // target_r = <s_i - s_j, k_r>_scaled (an integer: s_i - s_j in M,
        // k_r in K)
        Rat ip = Dot(diff, k_rows[r]);
        CHECK(ip.get_den() == 1) << "non-integral scaled inner product";
        Int num = ip.get_num();
        CHECK(fmpz_fits_si(num.raw())) << "target does not fit long";
        p.targets.push_back(fmpz_get_si(num.raw())); // target as int64
      }
      job.pairs.push_back(std::move(p));
    }
  return job;
}

void ScanMinimalShell(const ShellPool &pool, long expected_rows,
                      std::vector<ContactJob> &jobs) {
  if (jobs.empty())
    return;
  CHECK(!pool.shells().empty());
  const ShellPool::Shell &sh = pool.shells()[0];
  const long rows = static_cast<long>(sh.end - sh.begin);
  CHECK_EQ(rows, expected_rows)
      << "minimal shell is not complete; contact counts would be undercounts";
  const int n = JobDim(jobs);
  CHECK_EQ(n, pool.dim());
  std::vector<long> dots(MaxJobK(jobs));
  constexpr size_t kProgress = 4000000;
  for (size_t i = sh.begin; i < sh.end; ++i) {
    const int8_t *row = pool.PackedRow(i); // scaled int8 coordinates
    ApplyVector([&](int d) { return static_cast<long>(row[d]); }, n, jobs,
                dots);
    const size_t done = i - sh.begin;
    if (done > 0 && done % kProgress == 0)
      LOG(INFO) << "  ... " << done << " / " << rows << " scanned";
  }
}

void ScanMinimalVectors(const std::vector<IntVec> &mins,
                        std::vector<ContactJob> &jobs) {
  if (jobs.empty())
    return;
  const int n = JobDim(jobs);
  std::vector<long> dots(MaxJobK(jobs));
  for (const IntVec &x : mins) {
    CHECK_EQ(x.size(), n);
    // Minimal-vector coordinates are norm-bounded far below int64
    // (|e|^2 <= mu * scale), so get_si is exact.
    ApplyVector([&](int d) { return fmpz_get_si(x.at(d)); }, n, jobs, dots);
  }
}

std::vector<long> PerTranslateContacts(const ContactJob &job) {
  // beta = 0: the packing is the bare lattice L; every sphere touches
  // exactly the zero-fiber minimal vectors (see header).
  if (job.s == 1)
    return {job.zero_fiber};

  std::vector<long> per_translate(job.s, 0);
  for (const ContactPair &p : job.pairs) {
    CHECK_EQ(p.fiber_pos, p.fiber_neg)
        << "pair (" << p.i << "," << p.j
        << "): asymmetric fiber counts -- the scanned "
           "shell was not sign-complete";
    if (!p.at_beta)
      continue;
    // A minimal vector with pi_U(w) = s_j - s_i (the pair's `neg` direction
    // for i < j) carries a sphere of translate i onto a touching sphere of
    // translate j.
    per_translate[p.i] += p.fiber_neg;
    per_translate[p.j] += p.fiber_pos;
  }
  return per_translate;
}

long PackingKissingNumber(const ContactJob &job) {
  long kissing = 0;
  for (long n_i : PerTranslateContacts(job))
    kissing = std::max(kissing, n_i);
  return kissing;
}

} // namespace antipode::search
