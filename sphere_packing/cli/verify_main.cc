// Independent certificate verifier: rebuilds each certificate's ambient from
// scratch and re-runs the full exact verification. No search result is real
// until this binary accepts its certificate.
//
// A certificate carrying a kissing claim is always checked for internal
// consistency (the claimed relation against its own point-in-time
// kissing_record); --kissing additionally recounts the claimed packing
// kissing number itself against the complete minimal shell, one sweep per
// ambient (Leech: built in; P48: the pool cache in --pool_cache_dir, built
// once per machine by build_pool_cache_main).
//
//   bazel run -c opt //sphere_packing/cli:verify_main -- \
//       [--kissing] <cert.txtpb> [<cert.txtpb> ...]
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

#include <format>
#include <map>
#include <string>
#include <utility>
#include <vector>

ABSL_FLAG(bool, kissing, false,
          "Recount each accepted certificate's claimed kissing number "
          "against the complete minimal shell (P48 ambients load the pool "
          "cache from --pool_cache_dir, which must exist -- build it once "
          "with build_pool_cache_main). Without this flag a kissing claim "
          "is only checked for internal consistency.");
ABSL_FLAG(std::string, pool_cache_dir, "packings_out/pool_cache",
          "Directory of the packed minimal-shell disk cache "
          "(--kissing on P48 ambients).");

namespace antipode::cli {
namespace {

// One accepted certificate's kissing claim queued for the recount sweep.
struct KissingRecount {
  std::string path;
  long claimed_kissing = 0;
  search::ContactJob job;
};

// Recounts the queued kissing claims, one shell sweep per ambient. Returns
// false iff some recount disagrees with its certificate.
bool RecountKissing(
    std::map<std::string, std::vector<KissingRecount>> &by_ambient) {
  bool all_ok = true;
  for (auto &[ambient, claims] : by_ambient) {
    const lattices::Ambient &amb = lattices::GetAmbient(ambient);
    std::vector<search::ContactJob> jobs;
    jobs.reserve(claims.size());
    for (KissingRecount &c : claims)
      jobs.push_back(std::move(c.job));
    LOG(INFO) << "recounting " << jobs.size()
              << " kissing claim(s) against the " << ambient
              << " minimal shell...";
    if (ambient == "Leech") {
      search::ScanMinimalVectors(lattices::LeechMinimalVectors(), jobs);
    } else {
      const Int mu_scaled = lattices::ScaledMinNorm(amb);
      const std::string path =
          search::ShellCachePath(absl::GetFlag(FLAGS_pool_cache_dir), ambient);
      const search::ShellPool pool = search::LoadShellCache(
          path, lattices::AmbientGramHash(*amb.basis), mu_scaled,
          amb.num_minimal_vectors, static_cast<int>(amb.basis->Cols()));
      search::ValidateMinimalShell(pool, amb);
      search::ScanMinimalShell(pool, amb.num_minimal_vectors, jobs);
    }
    for (size_t i = 0; i < claims.size(); ++i) {
      const long counted = search::PackingKissingNumber(jobs[i]);
      if (counted == claims[i].claimed_kissing) {
        LOG(INFO) << claims[i].path << ": kissing recount " << counted
                  << " matches the claim";
      } else {
        LOG(ERROR) << claims[i].path << ": REJECT (kissing recount " << counted
                   << " != claimed " << claims[i].claimed_kissing << ")";
        all_ok = false;
      }
    }
  }
  return all_ok;
}

int Run(int argc, char **argv) {
  if (argc < 2) {
    LOG(ERROR) << "usage: verify_main [--kissing] <cert.txtpb> ...";
    return 2;
  }
  bool all_ok = true;
  std::map<std::string, std::vector<KissingRecount>> recount;
  for (int i = 1; i < argc; ++i) {
    auto cert = core::ReadCertificate(argv[i]);
    if (!cert.has_value()) {
      LOG(INFO) << argv[i] << ": REJECT (malformed certificate)";
      all_ok = false;
      continue;
    }
    const bool ok = core::VerifyCertificate(*cert);
    const bool has_kissing = !cert->kissing_record_relation().empty();
    LOG(INFO) << argv[i] << ": " << (ok ? "ACCEPT" : "REJECT") << " (dim "
              << cert->dim() << ", delta ~ " << cert->delta_float() << ", "
              << (cert->delta2_record_relation().empty()
                      ? "no"
                      : cert->delta2_record_relation())
              << " delta^2 record"
              << (has_kissing ? std::format(", kissing {} {} kissing record",
                                            cert->kissing(),
                                            cert->kissing_record_relation())
                              : "")
              << ")";
    all_ok &= ok;
    if (ok && has_kissing) {
      if (absl::GetFlag(FLAGS_kissing)) {
        core::PackingSpec c = core::SpecFromCertificate(*cert);
        KissingRecount kr;
        kr.path = argv[i];
        kr.claimed_kissing = cert->kissing();
        kr.job = search::MakeContactJob(c.k_basis, c.scale, c.s_points, c.mu,
                                        c.beta);
        recount[cert->ambient()].push_back(std::move(kr));
      } else {
        LOG(INFO) << argv[i]
                  << ": kissing count not recounted (rerun with "
                     "--kissing to sweep the minimal shell)";
      }
    }
  }
  if (!recount.empty())
    all_ok &= RecountKissing(recount);
  return all_ok ? 0 : 1;
}

} // namespace
} // namespace antipode::cli

int main(int argc, char **argv) {
  absl::SetProgramUsageMessage("verify_main [--kissing] <cert.txtpb> ...");
  // ParseCommandLine returns argv[0] plus the surviving positional args --
  // the cert paths Run iterates over.
  std::vector<char *> args = absl::ParseCommandLine(argc, argv);
  const antipode::cli::ScopedLogging logging(argv[0]);
  return antipode::cli::Run(static_cast<int>(args.size()), args.data());
}
