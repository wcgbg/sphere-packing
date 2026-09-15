// The closed-form head of the chain of Section 3 of the paper: the sections
// K6 = sqrt(3)E6 < K7 = sqrt(3)E7 < K8 = sqrt(3)E8 of P48p, whose orthogonal
// complements are the packings in dimensions 42, 41 and 40. All three are cut
// from the order-3 fixed lattice sqrt(3)(E8 + E8) of Section 3.1 (Nebe 2013,
// Prop. 4.8) and realized in the ambient's own coordinates: see
// core/chain_sections.h. --ambient=P48q and --ambient=P48n do the same in
// P48q and P48n, whose order-3 automorphisms have fixed lattices of the same
// type (P48m has none: its order-3 elements are fixed-point free).
//
// K9 and K10 are NOT produced here: they are found by sweeping the ambient's
// complete minimal shell (cli/section_extension_main --base=E8), which is why
// "almost the same way" is the most the paper claims for the whole chain.
//
// For each packing: BuildPacking re-verifies everything (saturation, det L =
// det K, delta^2, the cluster); the cluster engine then re-runs the paper's
// own auxiliary computation -- MaximizeCluster over the section's dual with
// beta <= --cluster_beta_cap and no point or clique-node cap, expected to
// return (s, beta) = (1, 0) for the three lattices and (2, 1/6) for E8 + A1
// (an engine result strictly better than the paper's would be a new record,
// so it is reported loudly rather than treated as an error); the exact
// kissing number is counted in one sweep of the complete P48p minimal shell
// (the disk cache in --pool_cache_dir, built once per machine by
// build_pool_cache_main; --kissing=false to skip); and the certificate is
// written to --output_dir/<name>.cert.txtpb for verify_main.
//
// The paper gives no coordinates, and a section's kissing number depends on
// its embedding, not only on its Gram (README, the two dim-45 Cor. 8
// entries): the kissing numbers here are those of THIS realization.
//
//   bazel build --config=opt //sphere_packing/cli:chain_main
//   bazel-bin/sphere_packing/cli/chain_main                  # P48p
//   bazel-bin/sphere_packing/cli/chain_main --ambient=P48q   # from the
//   repo root

#include "sphere_packing/base/exact.h"
#include "sphere_packing/base/published_records.h"
#include "sphere_packing/cli/emit_packing.h"
#include "sphere_packing/cli/logging.h"
#include "sphere_packing/core/certificate.h"
#include "sphere_packing/core/chain_sections.h"
#include "sphere_packing/core/packing.h"
#include "sphere_packing/lattices/ambients.h"
#include "sphere_packing/lattices/p48pq.h"
#include "sphere_packing/linalg/linalg.h"
#include "sphere_packing/search/cluster_engine.h"

#include "absl/flags/flag.h"
#include "absl/flags/parse.h"
#include "absl/flags/usage.h"
#include "absl/log/check.h"
#include "absl/log/log.h"

#include <format>
#include <optional>
#include <sstream>
#include <string>
#include <vector>

ABSL_FLAG(std::string, ambient, "P48p", "Ambient lattice: P48p|P48q|P48n.");
ABSL_FLAG(std::string, output_dir, "packings_out/runs",
          "Directory for the certificate files.");
ABSL_FLAG(bool, kissing, true,
          "Count each packing's exact kissing number against the complete "
          "minimal shell and record it in the certificate. Needs the pool "
          "cache in --pool_cache_dir; on a machine without it, pass "
          "--kissing=false or build it once with build_pool_cache_main "
          "--ambient=P48p.");
ABSL_FLAG(std::string, pool_cache_dir, "packings_out/pool_cache",
          "Directory of the packed minimal-shell disk cache.");
ABSL_FLAG(bool, cluster, true,
          "Re-run the paper's cluster computation: MaximizeCluster over each "
          "section's dual with beta <= --cluster_beta_cap and no point or "
          "clique-node cap.");
ABSL_FLAG(std::string, cluster_beta_cap, "1",
          "Exact beta cap (p or p/q, actual units) of the cluster pass; the "
          "paper used 1.");

namespace antipode::cli {
namespace {

std::string RatStr(const Rat &r) { return Rat(r).get_str(); }

// Column layout shared by the summary-table header and its data rows.
constexpr const char *kRowFormat = "{:<28}{:<4}{:<8}{:<12}{:<12}{:<12}{:<34}{}";

struct ClusterVerdict {
  long s = 0;
  Rat beta;
  bool better = false; // the engine beat the paper's cluster
};

// Prints one summary-table row and returns whether it matched the paper.
bool ReportRow(const core::PackingSpec &c, const core::Packing &r,
               std::optional<long> kissing,
               const std::optional<ClusterVerdict> &cluster) {
  std::string kiss = kissing.has_value() ? std::to_string(*kissing) : "-";
  std::string eng = cluster.has_value() ? std::format("({},{})", cluster->s,
                                                      RatStr(cluster->beta))
                                        : "-";
  std::string verdict = r.all_match ? "MATCH" : "FAIL";
  if (cluster.has_value() && cluster->better)
    verdict += " (ENGINE BEATS PAPER)";
  LOG(INFO) << std::format(kRowFormat, c.name, r.l, RatStr(r.det_l),
                           std::format("{:.7g}", r.delta), kiss, eng,
                           r.delta2.ToStringSqrt(), verdict);
  return r.all_match;
}

// The paper's auxiliary computation: the exact optimum antipode cluster over
// the section within beta <= cap, uncapped, compared with the cluster the
// spec carries (s = 1 for the lattices, the two-point cluster for E8 + A1).
ClusterVerdict RunClusterPass(const core::PackingSpec &c, const Rat &cap) {
  const IntMat k_gram = linalg::ActualGram(c.k_basis, c.scale);
  const int l = static_cast<int>(c.lambda_basis.Cols() - c.k_basis.Rows());
  search::ClusterOptions opts;
  opts.exact_enumeration = true;
  opts.beta_cap = cap;
  if (auto rec = base::RecordDelta2(l); rec.has_value())
    opts.delta2_record = *rec;
  opts.max_points = 0;
  opts.max_clique_nodes = 0;
  const search::ClusterResult res =
      search::MaximizeCluster(k_gram, c.mu, l, opts);
  CHECK(!res.truncated) << c.name << ": uncapped cluster pass was truncated";
  CHECK(res.certified) << c.name << ": cluster pass is not certified";
  const Rat expected = c.expected_delta2.ToRat();
  CHECK(res.delta2 >= expected)
      << c.name << ": the engine's optimum " << RatStr(res.delta2)
      << " is below the paper's cluster " << RatStr(expected);
  ClusterVerdict v;
  v.s = res.s;
  v.beta = res.beta;
  v.better = res.delta2 > expected;
  std::ostringstream rows;
  rows << res.cluster;
  LOG(INFO) << std::format(
      "{}: cluster pass (beta <= {}, uncapped): s = {}, beta = {}, delta = "
      "{:.9g}{}{}",
      c.name, RatStr(cap), res.s, RatStr(res.beta), res.delta,
      res.s > 1 ? "; dual coordinates " + rows.str() : "",
      v.better ? " -- *** STRICTLY DENSER THAN THE PAPER'S CLUSTER ***" : "");
  return v;
}

} // namespace
} // namespace antipode::cli

int main(int argc, char **argv) {
  absl::SetProgramUsageMessage(
      "chain_main [--ambient=P48p|P48q|P48n] [--kissing=false] "
      "[--cluster=false] [--output_dir=DIR]: build the "
      "closed-form head K6 < K7 < K8 of the chain (dims 42, 41, 40) and write "
      "their certificates.");
  const std::vector<char *> args = absl::ParseCommandLine(argc, argv);
  const antipode::cli::ScopedLogging logging(argv[0]);
  CHECK_EQ(args.size(), size_t{1});
  using namespace antipode;      // NOLINT(build/namespaces)
  using namespace antipode::cli; // NOLINT(build/namespaces)
  const bool count_kissing = absl::GetFlag(FLAGS_kissing);
  const bool run_cluster = absl::GetFlag(FLAGS_cluster);
  const std::string output_dir = absl::GetFlag(FLAGS_output_dir);

  const std::string ambient = absl::GetFlag(FLAGS_ambient);
  CHECK(ambient == "P48p" || ambient == "P48q" || ambient == "P48n")
      << "--ambient must be P48p, P48q or P48n, got " << ambient;
  LOG(INFO) << ambient << "...";
  const lattices::Ambient &amb = lattices::GetAmbient(ambient);
  // Rebuild the P48Lattice view of the cached ambient (one basis copy).
  lattices::P48Lattice p48{amb.name, *amb.basis, amb.scale};
  LOG(INFO) << "order-3 fixed lattice sqrt(3)(E8 + E8) and its sections...";
  const core::ChainSeed seed = core::BuildChainSeed(p48);
  std::vector<core::PackingSpec> constructions =
      core::MakeChainSections(p48, seed);
  // Rows 0..k-1 of the seed's E8 basis span K_k, so the chain's nesting is
  // structural here; this re-checks the determinants Theorem 4 predicts.
  core::CheckChainNesting(core::ChainBasis(seed, 8), amb.scale);

  LOG(INFO) << "verifying " << constructions.size() << " packings...";
  std::vector<core::Packing> results;
  results.reserve(constructions.size());
  for (const core::PackingSpec &c : constructions)
    results.push_back(core::BuildPacking(c));

  std::vector<std::optional<ClusterVerdict>> clusters(constructions.size());
  if (run_cluster) {
    const Rat cap(absl::GetFlag(FLAGS_cluster_beta_cap));
    for (size_t i = 0; i < constructions.size(); ++i)
      clusters[i] = RunClusterPass(constructions[i], cap);
  }

  std::vector<long> kissing(constructions.size(), -1);
  if (count_kissing) {
    LOG(INFO) << "counting exact kissing numbers...";
    kissing = CountKissing(amb, constructions,
                           absl::GetFlag(FLAGS_pool_cache_dir));
  }

  LOG(INFO) << std::format(kRowFormat, "packing", "l", "detL", "delta",
                           "kissing", "engine", "delta (exact)", "vs paper");
  LOG(INFO) << std::string(110, '-');

  bool all_ok = true;
  for (size_t i = 0; i < constructions.size(); ++i) {
    const std::optional<long> kiss =
        count_kissing ? std::optional<long>(kissing[i]) : std::nullopt;
    all_ok &= ReportRow(constructions[i], results[i], kiss, clusters[i]);
    const Certificate cert =
        EmitCertificate(constructions[i], results[i], amb.name, kiss,
                        output_dir)
            .cert;
    LOG(INFO) << std::format(
        "{}: delta^2 record relation {} (delta^2 record {}){}", constructions[i].name,
        cert.delta2_record_relation(), cert.delta2_record(),
        kiss.has_value()
            ? std::format(", kissing {} {} kissing record {}", *kiss,
                          cert.kissing_record_relation(), cert.kissing_record())
            : "");
  }

  LOG(INFO) << "Certificates written to " << output_dir << "/";
  LOG(INFO) << (all_ok ? "ALL PACKINGS MATCH THE PAPER"
                       : "SOME PACKINGS FAILED");
  LOG(INFO) << "K9 and K10 (dims 39 and 38) come from section_extension_main "
               "--base=E8; promoting a find into packings_out/records/ is a "
               "deliberate move.";
  return all_ok ? 0 : 1;
}
