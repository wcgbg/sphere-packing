// Builds the on-disk minimal-shell cache of a P48 ambient -- the one binary in
// the tree allowed to run the enumeration. Everything else
// (section_search_main, verify_main --kissing, cs82_cor8_main,
// kissing_scan_main) loads the cache and CHECK-fails when it is absent, so a
// missing cache is an immediate, actionable error instead of an accidental
// multi-hour tree walk.
//
// The complete shell is 52,416,000 vectors (2.5 GB packed, ~600 MB-1.1 GB
// gzipped on disk); enumerating it costs 8 h per ambient and once per
// machine. Re-running against an existing cache loads and re-verifies it
// (Gram hash, per-row exact norms, row count vs the ambient lattice's known
// minimal-shell size) rather than rebuilding, so this doubles as a cache
// integrity check.
//
//   bazel build -c opt //sphere_packing/cli:build_pool_cache_main
//   bazel-bin/sphere_packing/cli/build_pool_cache_main --ambient=P48p

#include "sphere_packing/base/exact.h"
#include "sphere_packing/cli/logging.h"
#include "sphere_packing/lattices/ambients.h"
#include "sphere_packing/search/shell_pool.h"

#include "absl/flags/flag.h"
#include "absl/flags/parse.h"
#include "absl/flags/usage.h"
#include "absl/log/check.h"
#include "absl/log/log.h"

#include <filesystem>
#include <format>
#include <string>
#include <vector>

ABSL_FLAG(std::string, ambient, "",
          "Ambient lattice whose minimal shell to cache: P48p, P48q, P48n "
          "or P48m (one per run). Leech needs no cache -- its 196560 "
          "minimal vectors are built into the binaries.");
ABSL_FLAG(std::string, pool_cache_dir, "packings_out/pool_cache",
          "Directory for the packed minimal-shell disk cache. Created if "
          "absent; the file is named <ambient>-minshell.pool.");

int main(int argc, char **argv) {
  absl::SetProgramUsageMessage(
      "build_pool_cache_main --ambient=P48p|P48q|P48n|P48m: enumerate and "
      "cache the ambient's complete minimal shell (hours, once per machine).");
  const std::vector<char *> args = absl::ParseCommandLine(argc, argv);
  const antipode::cli::ScopedLogging logging(argv[0]);
  CHECK_EQ(args.size(), size_t{1});
  // The layers are reached as //search::; the cli directive
  // picks up this file\'s own anonymous-namespace helpers.
  using namespace antipode;      // NOLINT(build/namespaces)
  using namespace antipode::cli; // NOLINT(build/namespaces)

  const std::string ambient = absl::GetFlag(FLAGS_ambient);
  const std::string pool_cache_dir = absl::GetFlag(FLAGS_pool_cache_dir);
  CHECK(!ambient.empty()) << "--ambient is required";
  CHECK(ambient != "Leech")
      << "Leech's minimal shell is built into the binaries; nothing to cache";
  CHECK(!pool_cache_dir.empty()) << "--pool_cache_dir must not be empty";

  LOG(INFO) << "Generating the " << ambient << " ambient...";
  const lattices::Ambient &amb = lattices::GetAmbient(ambient);
  const std::string path = search::ShellCachePath(pool_cache_dir, amb.name);
  const bool had_cache = std::filesystem::exists(path);
  if (had_cache) {
    LOG(INFO) << std::format("{} exists: loading and re-verifying it", path);
  } else {
    LOG(INFO) << std::format("{} does not exist: enumerating the "
                             "complete minimal shell (hours)",
                             path);
  }

  // Only the minimal shell: it is the sole thing ever cached (the deeper
  // shells are sampled per process in seconds and would be discarded here).
  CHECK(amb.mu.get_den() == Int(1))
      << amb.name << ": non-integral minimal norm";
  CHECK(amb.mu.get_num().fits_slong_p());
  search::ShellPoolOptions popts;
  popts.shell_norms = {amb.mu.get_num().get_si()};
  popts.cache_dir = pool_cache_dir;
  popts.require_cache = false; // the one place in the tree that enumerates
  const search::ShellPool pool = search::BuildShellPool(amb, popts);

  CHECK(std::filesystem::exists(path))
      << "the minimal shell was built but no cache was written to " << path;
  LOG(INFO) << std::format(
      "{}: {} minimal vectors {} {} ({:.2f} GB on disk)", amb.name, pool.size(),
      had_cache ? "verified against" : "cached in", path,
      static_cast<double>(std::filesystem::file_size(path)) / (1 << 30));
  return 0;
}
