// Exact per-sphere contact counts (kissing numbers) of a certified antipode
// packing, reported in full per-pair and per-translate detail. The counting
// itself lives in search/contacts.h (shared with section_search_main --kissing
// and verify_main --check_kissing); see that header for the mathematics.
//
// Certificates that share an ambient are scanned together, one sweep of the
// complete minimal shell per ambient. There is no early exit: every count
// needs the full shell.
//
//   bazel run -c opt //sphere_packing/cli:kissing_scan_main -- <cert.txtpb> ...
#include "sphere_packing/base/exact.h"
#include "sphere_packing/cli/logging.h"
#include "sphere_packing/core/certificate.h"
#include "sphere_packing/lattices/ambients.h"
#include "sphere_packing/lattices/leech.h"
#include "sphere_packing/search/contacts.h"
#include "sphere_packing/search/shell_pool.h"

#include "absl/flags/flag.h"
#include "absl/flags/parse.h"
#include "absl/flags/usage.h"
#include "absl/log/check.h"
#include "absl/log/log.h"

#include <map>
#include <string>
#include <utility>
#include <vector>

ABSL_FLAG(std::string, pool_cache_dir, "packings_out/pool_cache",
          "Directory of the packed minimal-shell disk cache (P48 ambients; "
          "build it once per machine with build_pool_cache_main).");

namespace antipode::cli {
namespace {

// One certificate queued for its ambient's sweep.
struct CertJob {
  std::string cert_path;
  int dim = 0;
  search::ContactJob job;
};

void Report(const std::string &cert_path, int dim,
            const search::ContactJob &job) {
  const Rat contact2 = job.mu - job.beta;
  LOG(INFO) << "==== " << cert_path << " (dim " << dim << ", s " << job.s
            << ") ====  mu = " << job.mu.get_str()
            << ", beta = " << job.beta.get_str()
            << ", contact dist^2 = mu - beta = " << contact2.get_str();

  bool beta_realized_at_mu = false;
  for (const search::ContactPair &p : job.pairs) {
    if (p.fiber_pos > 0 && !p.at_beta)
      LOG(INFO) << "  pair (" << p.i << "," << p.j
                << "): near miss, center dist^2 = " << (job.mu - p.d2).get_str()
                << " > mu - beta, " << p.fiber_pos << " minimal preimages";
    if (!p.at_beta)
      continue;
    LOG(INFO) << "  pair (" << p.i << "," << p.j << "): |s_i-s_j|^2 = beta, "
              << p.fiber_pos << " contacts per sphere"
              << (p.fiber_pos == 0 ? " (beta pair with NO minimal preimage)"
                                   : "");
    if (p.fiber_pos > 0)
      beta_realized_at_mu = true;
  }
  if (job.s == 1)
    LOG(INFO) << "  s = 1 (bare section): contacts are the minimal vectors "
                 "of L itself (the zero fiber), "
              << job.zero_fiber << " of them";

  const std::vector<long> per_translate = search::PerTranslateContacts(job);
  for (long i = 0; i < job.s; ++i)
    LOG(INFO) << "  translate " << i << ": " << per_translate[i]
              << " contacts per sphere";
  LOG(INFO) << "  => packing kissing number (max per-sphere contacts) = "
            << search::PackingKissingNumber(job);
  const bool dist_realized =
      job.s == 1 ? job.zero_fiber > 0 : beta_realized_at_mu;
  if (!dist_realized)
    LOG(INFO) << "  => the certified minimal distance is not realized at mu: "
                 "the packing is denser than certified";
}

int Run(int argc, char **argv) {
  const std::string cache_dir = absl::GetFlag(FLAGS_pool_cache_dir);
  const std::vector<std::string> certs(argv + 1, argv + argc);
  if (certs.empty()) {
    LOG(ERROR) << "usage: kissing_scan_main [--pool_cache_dir=DIR] "
                  "<cert.txtpb> ...";
    return 2;
  }

  // Group jobs by ambient so each minimal shell is swept once.
  std::map<std::string, std::vector<CertJob>> by_ambient;
  for (const std::string &path : certs) {
    auto cert = core::ReadCertificate(path);
    if (!cert.has_value()) {
      LOG(ERROR) << path << ": malformed certificate";
      continue;
    }
    core::PackingSpec c = core::SpecFromCertificate(*cert);
    CertJob cj;
    cj.cert_path = path;
    cj.dim = cert->dim();
    cj.job =
        search::MakeContactJob(c.k_basis, c.scale, c.s_points, c.mu, c.beta);
    by_ambient[cert->ambient()].push_back(std::move(cj));
  }

  for (auto &[ambient, cjobs] : by_ambient) {
    const lattices::Ambient &amb = lattices::GetAmbient(ambient);
    LOG(INFO) << "######## ambient " << ambient << " ########";
    std::vector<search::ContactJob> jobs;
    jobs.reserve(cjobs.size());
    for (CertJob &cj : cjobs)
      jobs.push_back(std::move(cj.job));
    if (ambient == "Leech") {
      const std::vector<IntVec> &mins = lattices::LeechMinimalVectors();
      LOG(INFO) << "scanning " << mins.size() << " Leech minimal vectors for "
                << jobs.size() << " certificate(s)";
      search::ScanMinimalVectors(mins, jobs);
    } else {
      const Int mu_scaled = lattices::ScaledMinNorm(amb);
      const std::string path = search::ShellCachePath(cache_dir, ambient);
      search::ShellPool pool = search::LoadShellCache(
          path, lattices::AmbientGramHash(*amb.basis), mu_scaled,
          amb.num_minimal_vectors, static_cast<int>(amb.basis->Cols()));
      LOG(INFO) << "scanning " << pool.size() << " " << ambient
                << " minimal vectors for " << jobs.size() << " certificate(s)";
      search::ScanMinimalShell(pool, amb.num_minimal_vectors, jobs);
    }
    for (size_t i = 0; i < cjobs.size(); ++i)
      Report(cjobs[i].cert_path, cjobs[i].dim, jobs[i]);
  }
  return 0;
}

} // namespace
} // namespace antipode::cli

int main(int argc, char **argv) {
  absl::SetProgramUsageMessage(
      "kissing_scan_main [--pool_cache_dir=DIR] <cert.txtpb> ...: exact "
      "per-sphere contact counts of certified packings.");
  std::vector<char *> args = absl::ParseCommandLine(argc, argv);
  const antipode::cli::ScopedLogging logging(argv[0]);
  return antipode::cli::Run(static_cast<int>(args.size()), args.data());
}
