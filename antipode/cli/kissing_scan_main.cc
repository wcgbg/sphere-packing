// Exact per-sphere contact counts (kissing numbers) of a certified antipode
// packing.
//
// In A(S) every sphere of translate i touches a sphere of translate j iff
// some w in Lambda with pi_U(w) = s_j - s_i has |w|^2 = mu and
// |s_j - s_i|^2 = beta: the squared center distance is |w|^2 - |s_j-s_i|^2
// >= mu - beta with equality exactly then, and same-translate centers differ
// by an L vector of norm >= mu > mu - beta. So the complete minimal shell of
// the ambient determines every contact: the per-sphere contact count of
// translate i is
//
//   N_i = sum_{j != i, |s_i-s_j|^2 = beta} #{ w minimal : pi_U(w) = s_j-s_i }
//
// and max_i N_i is the packing's kissing number -- a lower bound for the
// kissing number problem in dimension l. Counts are exact: pi_U(w) = d is
// tested as Dot(w, k_r) = Dot(d, k_r) for every K-row (equality of scaled
// inner products against a spanning set of U), and the scanned shell is the
// complete cached minimal shell whose row count is CHECKed against the
// ambient's known kissing number.
//
// Certificates that share an ambient are scanned together, one sweep per
// ambient. There is no early exit: every count needs the full shell.
//
//   bazel run -c opt //antipode/cli:kissing_scan_main -- <cert.txtpb> ...
#include "antipode/base/exact.h"
#include "antipode/cli/logging.h"
#include "antipode/core/certificate.h"
#include "antipode/lattices/ambients.h"
#include "antipode/lattices/leech.h"
#include "antipode/search/pools.h"

#include "absl/log/check.h"
#include "absl/log/log.h"

#include <cstdint>
#include <map>
#include <string>
#include <vector>

namespace antipode {
namespace {

struct Pair {
  int i = 0;
  int j = 0;
  Rat d2;                // |s_i - s_j|^2 (actual)
  std::vector<long> tgt; // scaled targets Dot(s_i-s_j, k_r), r = 0..k-1
  long pos = 0;          // # minimal vectors with pi_U(w) = s_i - s_j
  long neg = 0;          // # minimal vectors with pi_U(w) = s_j - s_i
};

// One certificate's reconstructed section: its K rows (as int arrays for a fast
// dot against packed shell rows) and its list of pairs to count.
struct CertJob {
  std::string cert_path;
  int dim = 0;
  long s = 0;
  Rat beta;
  Rat mu;
  std::vector<std::vector<long>> kr; // K rows, scaled integer coordinates
  std::vector<Pair> pairs;
};

std::vector<Pair> BuildPairs(const Construction &c) {
  const long n = c.k_basis.Cols();
  const long k = c.k_basis.Rows();
  const Int &scale = c.scale;
  std::vector<RatVec> k_rows;
  for (long r = 0; r < k; ++r)
    k_rows.push_back(ToRatVec(c.k_basis.RowVec(r)));

  std::vector<Pair> pairs;
  const long s = static_cast<long>(c.s_points.size());
  for (long i = 0; i < s; ++i)
    for (long j = i + 1; j < s; ++j) {
      RatVec diff(n);
      for (long d = 0; d < n; ++d)
        fmpq_sub(diff.at(d), c.s_points[i].at(d), c.s_points[j].at(d));
      Pair p;
      p.i = i;
      p.j = j;
      p.d2 = Dot(diff, diff) / scale; // actual squared distance
      for (long r = 0; r < k; ++r) {
        // target_r = <s_i - s_j, k_r>_scaled (an integer: s_i-s_j in M, k_r in
        // K)
        Rat ip = Dot(diff, k_rows[r]);
        CHECK(ip.get_den() == 1) << "non-integral scaled inner product";
        Int num = ip.get_num();
        CHECK(fmpz_fits_si(num.raw())) << "target does not fit long";
        p.tgt.push_back(fmpz_get_si(num.raw()));
      }
      pairs.push_back(std::move(p));
    }
  return pairs;
}

// Counts the pairs whose target tuple equals the scaled inner products `dots`
// (= Dot(w, k_r)) with either sign. `dots` must be filled for r = 0..k-1
// where k = p.tgt.size() (the job's #K-rows).
void CountHits(const std::vector<long> &dots, std::vector<Pair> &pairs) {
  for (Pair &p : pairs) {
    const long k = p.tgt.size();
    bool eq = true, neg = true;
    for (long r = 0; r < k; ++r) {
      if (dots[r] != p.tgt[r])
        eq = false;
      if (dots[r] != -p.tgt[r])
        neg = false;
      if (!eq && !neg)
        break;
    }
    if (eq)
      ++p.pos;
    if (neg)
      ++p.neg;
  }
}

// Applies one ambient minimal vector (given as int coordinates fetched via
// `coord(d)`) to every job sharing the ambient.
template <typename CoordFn>
void ApplyVector(CoordFn coord, int n, std::vector<CertJob> &jobs,
                 std::vector<long> &dots) {
  for (CertJob &job : jobs) {
    const long k = job.kr.size();
    for (long r = 0; r < k; ++r) {
      long acc = 0;
      const std::vector<long> &kv = job.kr[r];
      for (int d = 0; d < n; ++d)
        acc += coord(d) * kv[d]; // scaled <w, k_r>, exact int64
      dots[r] = acc;
    }
    CountHits(dots, job.pairs);
  }
}

void ScanLeech(std::vector<CertJob> &jobs) {
  const std::vector<IntVec> &mins = LeechMinimalVectors();
  LOG(INFO) << "scanning " << mins.size() << " Leech minimal vectors for "
            << jobs.size() << " certificate(s)";
  std::vector<long> dots(16);
  for (const IntVec &x : mins)
    ApplyVector([&](int d) { return fmpz_get_si(x.at(d)); }, kLeechDim, jobs,
                dots);
}

void ScanP48(const std::string &name, const IntMat &lambda_basis, const Rat &mu,
             const Int &scale, const std::string &cache_dir,
             std::vector<CertJob> &jobs) {
  const int n = lambda_basis.Cols();
  const uint64_t hash = AmbientGramHash(lambda_basis);
  Int mu_scaled = Int((mu * scale).get_num()); // mu*scale is integral
  const long rows = 52416000;
  const std::string path = cache_dir + "/" + name + "-minshell.pool";
  search::VectorPool pool =
      search::LoadShellCache(path, hash, mu_scaled, rows, n);
  const size_t total = pool.size();
  LOG(INFO) << "scanning " << total << " " << name << " minimal vectors for "
            << jobs.size() << " certificate(s)";
  std::vector<long> dots(16);
  constexpr size_t kProgress = 4000000;
  for (size_t idx = 0; idx < total; ++idx) {
    const int8_t *row = pool.PackedRow(idx); // scaled int8 coordinates
    ApplyVector([&](int d) { return static_cast<long>(row[d]); }, n, jobs,
                dots);
    if (idx > 0 && idx % kProgress == 0)
      LOG(INFO) << "  ... " << idx << " / " << total << " scanned";
  }
}

void Report(const CertJob &job) {
  const Rat contact2 = job.mu - job.beta;
  LOG(INFO) << "==== " << job.cert_path << " (dim " << job.dim << ", s "
            << job.s << ") ====  mu = " << job.mu.get_str()
            << ", beta = " << job.beta.get_str()
            << ", contact dist^2 = mu - beta = " << contact2.get_str();

  // Per-sphere contact counts per translate. A minimal vector with
  // pi_U(w) = s_j - s_i (the pair's `neg` direction for i < j) carries a
  // sphere of translate i onto a touching sphere of translate j.
  std::vector<long> per_translate(job.s, 0);
  bool beta_realized_at_mu = false;
  for (const Pair &p : job.pairs) {
    const bool is_beta = (p.d2 == job.beta);
    if (p.pos != p.neg)
      LOG(WARNING) << "  pair (" << p.i << "," << p.j << "): asymmetric counts "
                   << p.pos << " vs " << p.neg
                   << " -- scanned shell is not sign-complete";
    if (p.pos > 0 && !is_beta)
      LOG(INFO) << "  pair (" << p.i << "," << p.j
                << "): near miss, center dist^2 = " << (job.mu - p.d2).get_str()
                << " > mu - beta, " << p.pos << " minimal preimages";
    if (!is_beta)
      continue;
    LOG(INFO) << "  pair (" << p.i << "," << p.j << "): |s_i-s_j|^2 = beta, "
              << p.pos << " contacts per sphere"
              << (p.pos == 0 ? " (beta pair with NO minimal preimage)" : "");
    if (p.pos > 0)
      beta_realized_at_mu = true;
    per_translate[p.i] += p.neg;
    per_translate[p.j] += p.pos;
  }

  long kissing = 0;
  for (long i = 0; i < job.s; ++i) {
    LOG(INFO) << "  translate " << i << ": " << per_translate[i]
              << " contacts per sphere";
    if (per_translate[i] > kissing)
      kissing = per_translate[i];
  }
  LOG(INFO) << "  => packing kissing number (max per-sphere contacts) = "
            << kissing;
  if (!beta_realized_at_mu)
    LOG(INFO) << "  => NO beta pair has a minimal preimage: min dist^2 > "
                 "mu - beta, the packing is denser than certified";
}

int Run(int argc, char **argv) {
  std::string cache_dir = "packings_out/pool_cache";
  std::vector<std::string> certs;
  for (int i = 1; i < argc; ++i) {
    std::string a = argv[i];
    if (a.rfind("--cache_dir=", 0) == 0)
      cache_dir = a.substr(std::string("--cache_dir=").size());
    else
      certs.push_back(a);
  }
  if (certs.empty()) {
    LOG(ERROR)
        << "usage: kissing_scan_main [--cache_dir=DIR] <cert.txtpb> ...";
    return 2;
  }

  // Group jobs by ambient so each minimal shell is swept once.
  std::map<std::string, std::vector<CertJob>> by_ambient;
  for (const std::string &path : certs) {
    auto cert = ReadCertificate(path);
    if (!cert.has_value()) {
      LOG(ERROR) << path << ": malformed certificate";
      continue;
    }
    Construction c = ConstructionFromCertificate(*cert);
    CertJob job;
    job.cert_path = path;
    job.dim = cert->dim();
    job.s = cert->s();
    job.beta = c.beta;
    job.mu = c.mu;
    const long k = c.k_basis.Rows();
    const int n = c.k_basis.Cols();
    job.kr.assign(k, std::vector<long>(n));
    for (long r = 0; r < k; ++r)
      for (int d = 0; d < n; ++d)
        job.kr[r][d] = fmpz_get_si(c.k_basis.RowVec(r).at(d));
    job.pairs = BuildPairs(c);
    by_ambient[cert->ambient()].push_back(std::move(job));
  }

  for (auto &[ambient, jobs] : by_ambient) {
    const Ambient &amb = GetAmbient(ambient);
    LOG(INFO) << "######## ambient " << ambient << " ########";
    if (ambient == "Leech")
      ScanLeech(jobs);
    else
      ScanP48(ambient, *amb.basis, amb.mu, amb.scale, cache_dir, jobs);
    for (const CertJob &job : jobs)
      Report(job);
  }
  return 0;
}

} // namespace
} // namespace antipode

int main(int argc, char **argv) {
  const antipode::ScopedLogging logging(argv[0]);
  return antipode::Run(argc, argv);
}
