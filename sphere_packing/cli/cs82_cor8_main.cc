// Reproduces the sphere packings of Conway-Sloane 1982 (Laminated Lattices),
// Corollary 8: the sections of P48p orthogonal to sqrt(3)A1, A2, A3,
// sqrt(3)D4..D7 and S7..S10 -- packing dimensions 47..38 (n = 1..10, with
// both classes in dimension 41), the 1982 records in dimensions 43..39.
//
// The complements are constructed directly in the frame of the corollary's
// proof (its reference [26] = Leech-Sloane 1971 builds P48p exactly as this
// repo does), never realized by search: see MakeCs82Cor8Sections. The
// kissing numbers are exact counts for these embeddings; the corollary's frame
// condition admits any weight-15 codeword support, and this repo pins one.
//
// Prints a summary table checked against the corollary's exact center
// densities, counts each packing's exact kissing number (one sweep of the
// complete P48p minimal shell, loaded from --pool_cache_dir; built once per
// machine by build_pool_cache_main -- pass --kissing=false to
// skip on a machine without it), and writes each packing's certificate to
// --output_dir/<name>.cert.txtpb, independently re-checkable with
// verify_main.
//
//   bazel build --config=opt //sphere_packing/cli:cs82_cor8_main
//   bazel-bin/sphere_packing/cli/cs82_cor8_main   # from the repo root

#include "sphere_packing/base/exact.h"
#include "sphere_packing/cli/logging.h"
#include "sphere_packing/core/certificate.h"
#include "sphere_packing/core/cs82_cor8.h"
#include "sphere_packing/core/packing.h"
#include "sphere_packing/lattices/ambients.h"
#include "sphere_packing/lattices/p48pq.h"
#include "sphere_packing/search/contacts.h"
#include "sphere_packing/search/shell_pool.h"

#include "absl/flags/flag.h"
#include "absl/flags/parse.h"
#include "absl/flags/usage.h"
#include "absl/log/check.h"
#include "absl/log/log.h"

#include <filesystem>
#include <format>
#include <optional>
#include <string>
#include <vector>

ABSL_FLAG(std::string, output_dir, "packings_out/reproductions/cs82cor8",
          "Directory for the certificate files.");
ABSL_FLAG(bool, kissing, true,
          "Count each packing's exact kissing number against the complete "
          "minimal shell and record it in the certificate. Needs the pool "
          "cache in --pool_cache_dir; on a machine without it, pass "
          "--kissing=false or build it once with build_pool_cache_main "
          "--ambient=P48p.");
ABSL_FLAG(std::string, pool_cache_dir, "packings_out/pool_cache",
          "Directory of the packed minimal-shell disk cache.");

namespace antipode::cli {
namespace {

std::string RatStr(const Rat &r) { return Rat(r).get_str(); }

// Column layout shared by the summary-table header and its data rows.
constexpr const char *kRowFormat = "{:<18}{:<4}{:<8}{:<12}{:<12}{:<28}{}";

// Prints one summary-table row and returns whether it matched the paper.
bool ReportRow(const core::PackingSpec &c, const core::Packing &r,
               std::optional<long> kissing) {
  std::string kiss = kissing.has_value() ? std::to_string(*kissing) : "-";
  std::string verdict = r.all_match ? "MATCH" : "FAIL";
  LOG(INFO) << std::format(kRowFormat, c.name, r.l, RatStr(r.det_l),
                           std::format("{:.7g}", r.delta), kiss,
                           r.delta2.ToStringSqrt(), verdict);
  return r.all_match;
}

// Counts every packing's exact kissing number in one sweep of the complete
// P48p minimal shell (the disk cache). Returns them in construction order.
std::vector<long>
CountKissing(const std::vector<core::PackingSpec> &constructions) {
  const lattices::Ambient &amb = lattices::GetAmbient("P48p");
  std::vector<search::ContactJob> jobs;
  jobs.reserve(constructions.size());
  for (const core::PackingSpec &c : constructions)
    jobs.push_back(
        search::MakeContactJob(c.k_basis, c.scale, c.s_points, c.mu, c.beta));
  const Int mu_scaled = lattices::ScaledMinNorm(amb);
  search::ShellPool pool = search::LoadShellCache(
      search::ShellCachePath(absl::GetFlag(FLAGS_pool_cache_dir), amb.name),
      lattices::AmbientGramHash(*amb.basis), mu_scaled, amb.num_minimal_vectors,
      static_cast<int>(amb.basis->Cols()));
  LOG(INFO) << "scanning " << pool.size() << " P48p minimal vectors for "
            << jobs.size() << " packing(s)";
  search::ScanMinimalShell(pool, amb.num_minimal_vectors, jobs);
  std::vector<long> kissing;
  kissing.reserve(jobs.size());
  for (const search::ContactJob &job : jobs)
    kissing.push_back(search::PackingKissingNumber(job));
  return kissing;
}

} // namespace
} // namespace antipode::cli

int main(int argc, char **argv) {
  absl::SetProgramUsageMessage(
      "cs82_cor8_main [--kissing=false] [--output_dir=DIR]: reproduce the "
      "Conway-Sloane 1982 Cor. 8 packings and write their certificates.");
  const std::vector<char *> args = absl::ParseCommandLine(argc, argv);
  const antipode::cli::ScopedLogging logging(argv[0]);
  CHECK_EQ(args.size(), size_t{1});
  // The layers are reached as //search::; the cli directive
  // picks up this file\'s own anonymous-namespace helpers.
  using namespace antipode;      // NOLINT(build/namespaces)
  using namespace antipode::cli; // NOLINT(build/namespaces)
  const bool count_kissing = absl::GetFlag(FLAGS_kissing);
  const std::string output_dir = absl::GetFlag(FLAGS_output_dir);

  LOG(INFO) << "P48p (Pless symmetry code)...";
  const lattices::Ambient &amb = lattices::GetAmbient("P48p");
  // Rebuild the P48Lattice view of the cached ambient (one basis copy).
  lattices::P48Lattice p48{amb.name, *amb.basis, amb.scale};
  std::vector<core::PackingSpec> constructions =
      core::MakeCs82Cor8Sections(p48);

  LOG(INFO) << "verifying " << constructions.size() << " Cor. 8 packings...";
  std::vector<core::Packing> results;
  results.reserve(constructions.size());
  for (const core::PackingSpec &c : constructions)
    results.push_back(core::BuildPacking(c));

  std::vector<long> kissing(constructions.size(), -1);
  if (count_kissing) {
    LOG(INFO) << "counting exact kissing numbers...";
    kissing = CountKissing(constructions);
  }

  LOG(INFO) << std::format(kRowFormat, "packing", "l", "detL", "delta",
                           "kissing", "delta (exact)", "vs paper");
  LOG(INFO) << std::string(90, '-');

  bool all_ok = true;
  std::filesystem::create_directories(output_dir);
  for (size_t i = 0; i < constructions.size(); ++i) {
    const std::optional<long> kiss =
        count_kissing ? std::optional<long>(kissing[i]) : std::nullopt;
    all_ok &= ReportRow(constructions[i], results[i], kiss);
    core::WriteCertificate(
        output_dir + "/" + constructions[i].name + ".cert.txtpb",
        core::MakeCertificate(constructions[i], results[i], "P48p", kiss));
  }

  LOG(INFO) << "Certificates written to " << output_dir << "/";
  LOG(INFO) << (all_ok ? "ALL PACKINGS MATCH THE PAPER"
                       : "SOME PACKINGS FAILED");
  return all_ok ? 0 : 1;
}
