// Certify the bounded cluster optimum of an already discovered section.
// No stochastic search, shell cache, point cap, or clique-node limit is used.
#include "sphere_packing/base/exact.h"
#include "sphere_packing/cli/logging.h"
#include "sphere_packing/core/certificate.h"
#include "sphere_packing/linalg/linalg.h"
#include "sphere_packing/search/cluster_engine.h"

#include "absl/flags/flag.h"
#include "absl/flags/parse.h"
#include "absl/flags/usage.h"
#include "absl/log/check.h"
#include "absl/log/log.h"

#include <chrono>
#include <string>

ABSL_FLAG(std::string, beta_cap, "1", "Exact squared-diameter cap (p or p/q).");

int main(int argc, char **argv) {
  absl::SetProgramUsageMessage(
      "section_cluster_main [--beta_cap=1] <cert.txtpb>...: certify each "
      "section's bounded cluster optimum with exact enumeration.");
  const auto args = absl::ParseCommandLine(argc, argv);
  const antipode::cli::ScopedLogging logging(argv[0]);
  CHECK_GE(args.size(), size_t{2});
  using namespace antipode;
  search::ClusterOptions opts;
  opts.beta_cap = Rat(absl::GetFlag(FLAGS_beta_cap));
  opts.exact_enumeration = true;
  for (size_t i = 1; i < args.size(); ++i) {
    const auto cert = core::ReadCertificate(args[i]);
    CHECK(cert.has_value()) << "cannot read " << args[i];
    CHECK(core::VerifyCertificate(*cert)) << "invalid certificate " << args[i];
    const auto spec = core::SpecFromCertificate(*cert);
    const IntMat g = linalg::ActualGram(spec.k_basis, spec.scale);
    const int l = spec.lambda_basis.Cols() - spec.k_basis.Rows();
    LOG(INFO) << args[i]
              << ": exact cluster maximization, beta <= " << *opts.beta_cap
              << ", no point or clique-node cap";
    const auto start = std::chrono::steady_clock::now();
    const auto result = search::MaximizeCluster(g, spec.mu, l, opts);
    CHECK(result.certified && !result.truncated);
    CHECK(result.delta2 >= spec.expected_delta2.ToRat())
        << "optimum below certificate's density (check beta_cap)";
    LOG(INFO) << args[i] << ": CERTIFIED bounded optimum: s=" << result.s
              << ", beta=" << result.beta << ", delta^2=" << result.delta2
              << ", matches certificate="
              << (result.delta2 == spec.expected_delta2.ToRat()) << ", seconds="
              << std::chrono::duration<double>(
                     std::chrono::steady_clock::now() - start)
                     .count();
  }
}
