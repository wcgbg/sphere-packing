// Stochastic search for dense cross-sections: parallel simulated-annealing /
// basin-hopping chains over k-tuples of ambient vectors, k = 3..6 (dims 21-18
// on Leech,
// 45-42 on P48p/P48q/P48n/P48m). Any find whose exact delta^2 beats the
// tabulated delta^2 record (or, with --kissing, whose exact kissing number
// beats the tabulated kissing record) is re-verified end-to-end through
// BuildPacking and written as a certificate for verify_main; nothing is claimed
// on the strength of the search loop alone. Keep `bazel test
// //sphere_packing/...` green before trusting any run of this binary.
//
// Chains run open-ended until Ctrl-C (which finishes in-flight chains,
// re-scores the top list and certifies any record-beaters before exiting).
//
//   bazel run -c opt //sphere_packing/cli:section_search_main --
//       --ambient=P48n --ks=5 --pool_cap_per_shell=100000000 [--seed=S]
//
// To replay a logged "@ seed = S, chain = C" find, run only those chains:
//   ... --ks=<k> --seed=S --only_chains=C[,C2,...]
#include "sphere_packing/base/exact.h"
#include "sphere_packing/base/published_records.h"
#include "sphere_packing/cli/emit_packing.h"
#include "sphere_packing/cli/logging.h"
#include "sphere_packing/core/certificate.h"
#include "sphere_packing/core/chlww25_sections.h"
#include "sphere_packing/core/cs82_cor8.h"
#include "sphere_packing/core/cs96_sections.h"
#include "sphere_packing/core/leech_packings.h"
#include "sphere_packing/core/packing.h"
#include "sphere_packing/core/section_spec.h"
#include "sphere_packing/lattices/ambients.h"
#include "sphere_packing/lattices/p48pq.h"
#include "sphere_packing/linalg/linalg.h"
#include "sphere_packing/search/cluster_engine.h"
#include "sphere_packing/search/contacts.h"
#include "sphere_packing/search/section_search.h"
#include "sphere_packing/search/shell_pool.h"

#include "absl/flags/flag.h"
#include "absl/flags/parse.h"
#include "absl/flags/usage.h"
#include "absl/log/check.h"
#include "absl/log/log.h"

#include <algorithm>
#include <cmath>
#include <csignal>
#include <cstdint>
#include <filesystem>
#include <format>
#include <map>
#include <mutex>
#include <optional>
#include <sstream>
#include <string>
#include <thread>
#include <unistd.h>
#include <utility>
#include <vector>

ABSL_FLAG(std::string, ambient, "Leech",
          "Ambient lattice: Leech, P48p, P48q, P48n or P48m.");
ABSL_FLAG(std::string, ks, "3,4,5,6",
          "Comma-separated section dimensions k to search (dim = n - k).");
ABSL_FLAG(int64_t, iters, 20000, "Proposed moves per chain.");
ABSL_FLAG(std::string, only_chains, "",
          "Comma-separated chain indices to run (the values printed in "
          "'chain = N' log lines), in parallel across --jobs workers; "
          "applies to each k in --ks. Empty = run open-ended chains "
          "0, 1, 2, ... until Ctrl-C. Replays a logged find "
          "without paying for the chains before it (sampled deep pool "
          "shells are rebuilt per process, so a replay is exact only up "
          "to the chain's first swap from a sampled shell).");
ABSL_FLAG(int32_t, jobs, 0,
          "Worker threads running the parallel chains (0 = hardware "
          "concurrency). --jobs=1 runs the chains serially.");
ABSL_FLAG(uint64_t, seed, 1, "Master RNG seed.");
ABSL_FLAG(int32_t, final_beta_cap_pct, 50,
          "Beta cap for the exact re-score of the top sections (and for "
          "certification).");
ABSL_FLAG(int64_t, final_max_points, 10000,
          "Dual-point guard for the final re-score / certification.");
ABSL_FLAG(int64_t, final_clique_nodes, 2000000,
          "Max-clique node budget for the final re-score / certification.");
ABSL_FLAG(std::string, pool_norms, "",
          "Comma-separated actual norms of the pool shells (first = mu). "
          "Empty = ambient default: Leech 4,6,8; P48 6,8,10. The minimal "
          "shell is always COMPLETE (196560 for Leech, built in; 52416000 "
          "rows / 2.5 GB packed for P48, loaded from --pool_cache_dir).");
ABSL_FLAG(std::string, pool_cache_dir, "packings_out/pool_cache",
          "Directory of the packed minimal-shell disk cache. For a P48 "
          "ambient the cache must already be there: build it once per "
          "machine with build_pool_cache_main --ambient=<name> (hours). "
          "This binary never enumerates the shell itself.");
ABSL_FLAG(uint64_t, pool_cap_per_shell, 1'000'000,
          "Cap on each sampled deeper pool shell.");
ABSL_FLAG(int32_t, top_keep, 8, "Distinct best sections kept per k.");
ABSL_FLAG(uint64_t, memo_max, 2'000'000,
          "Cap on resident score-memo entries per k (0 = unbounded). "
          "The memo is a cache only: eviction re-evaluates a revisited "
          "section, never changes a result. The cap is what lets the "
          "open-ended run hold steady memory instead "
          "of OOMing after hours.");
ABSL_FLAG(int64_t, stagnation_restart, 500,
          "Restart a chain after this many proposals without improvement.");
ABSL_FLAG(double, t0, 1.0,
          "Initial annealing temperature (log delta^2 units).");
ABSL_FLAG(double, t1, 0.02, "Final annealing temperature.");
ABSL_FLAG(double, p_swap, 0.6, "Probability of a pool-swap move (vs perturb).");
ABSL_FLAG(std::string, cert_dir, "packings_out/runs",
          "Directory the record-beating certificates are written to. This "
          "is scratch: promoting a find into packings_out/records/ is a "
          "deliberate move, not something a search run does.");
ABSL_FLAG(bool, verbose, false, "Progress lines on new bests and chain ends.");
ABSL_FLAG(bool, kissing, false,
          "After the search, compute the exact packing kissing number of "
          "every kept top find (one sweep of the resident complete minimal "
          "shell per k), rank the report by kissing, and certify any find "
          "whose kissing beats the tabulated kissing record "
          "(RecordKissing); certificates then carry the "
          "kissing claim. Delta^2-record certification is unchanged. "
          "Kissing-focused runs should raise --top_keep: only the kept "
          "finds are ever scanned.");

namespace antipode::cli {
namespace {

// SIGINT handler: ask the running search to wind down gracefully (finish the
// in-flight chains, re-score the top list, certify any record-beaters, report),
// then restore the default disposition so a second Ctrl-C aborts hard in case a
// chain is wedged in a long engine call. Only async-signal-safe calls here:
// RequestStop() sets a lock-free atomic, signal()/write() are signal-safe, and
// LOG is deliberately avoided (it is not).
void HandleInterrupt(int sig) {
  search::RequestStop();
  std::signal(sig, SIG_DFL);
  static const char msg[] =
      "\nCtrl-C received: finishing current chains and reporting; press "
      "Ctrl-C again to abort immediately.\n";
  ssize_t rc = write(STDERR_FILENO, msg, sizeof(msg) - 1);
  (void)rc;
}

std::vector<long> SplitLongs(const std::string &s) {
  std::vector<long> out;
  std::stringstream ss(s);
  std::string item;
  while (std::getline(ss, item, ','))
    if (!item.empty())
      out.push_back(std::stol(item));
  return out;
}

// The published constructions of an ambient, built once per process (the
// Leech ones re-realize their sections from the minimal-vector pool on every
// call, which is worth caching across the per-k loop).
const std::vector<core::PackingSpec> &
PublishedConstructions(const lattices::Ambient &amb) {
  // Per-k threads call this concurrently; the map (and the one-time build)
  // is guarded. Returned references stay valid: map nodes are stable and
  // nothing is ever erased.
  static std::mutex mu;
  static std::map<std::string, std::vector<core::PackingSpec>> cache;
  std::lock_guard<std::mutex> lock(mu);
  auto [it, inserted] = cache.try_emplace(amb.name);
  if (inserted) {
    std::vector<core::PackingSpec> &out = it->second;
    if (amb.name == "Leech") {
      out.push_back(core::MakeV20());
      out.push_back(core::MakeV22());
      for (core::PackingSpec &c : core::MakeChlww25LeechSections())
        out.push_back(std::move(c));
    } else if (amb.name == "P48p" || amb.name == "P48q") {
      // Rebuild the P48Lattice view of the cached ambient (one basis copy).
      lattices::P48Lattice p48{amb.name, *amb.basis, amb.scale};
      for (core::PackingSpec &c : core::MakeCs96P48Sections(p48))
        out.push_back(std::move(c));
      if (amb.name == "P48p") {
        for (core::PackingSpec &c : core::MakeChlww25P48Sections(p48))
          out.push_back(std::move(c));
        // M9: the Cor. 8 complements (k = 5..9) -- record-basin seeds for
        // both objectives in dims 39-43.
        for (core::PackingSpec &c : core::MakeCs82Cor8Sections(p48))
          out.push_back(std::move(c));
      }
    } // P48n/P48m: no published antipode sections exist; chains cold-start.
  }
  return it->second;
}

// Published section bases of rank k in this ambient, as starting sections.
std::vector<IntMat> PublishedSeeds(const lattices::Ambient &amb, int k) {
  std::vector<IntMat> seeds;
  for (const core::PackingSpec &c : PublishedConstructions(amb))
    if (c.k_basis.Rows() == k)
      seeds.push_back(c.k_basis);
  return seeds;
}

// Re-verifies a record-beating find end-to-end and writes its certificate.
// `packing_kissing` (set iff --kissing computed it) travels into the
// certificate's kissing claim.
void CertifyFind(const lattices::Ambient &amb,
                 const search::ScoredSection &find, int dim,
                 const Factored &delta2_record, int index,
                 std::optional<long> packing_kissing) {
  // Mirror the final-pass engine options exactly so the deterministic re-run
  // reproduces the find (a truncated lower bound included).
  search::ClusterOptions copts;
  copts.beta_cap = find.scored_beta_cap;
  copts.delta2_record = delta2_record;
  copts.max_points = absl::GetFlag(FLAGS_final_max_points);
  copts.max_clique_nodes = absl::GetFlag(FLAGS_final_clique_nodes);
  const search::ClusterResult r =
      search::MaximizeCluster(find.k_gram, amb.mu, dim, copts);
  CHECK(r.delta2 == find.delta2) << "engine re-run disagreed with the search";
  // The certified cluster must be exactly the one the final re-score kept --
  // it is the cluster any kissing claim was counted on.
  CHECK(r.cluster == find.cluster)
      << "engine re-run returned a different cluster";

  core::PackingSpec c;
  c.name = std::format("{}-sa-dim{}-{}", amb.name, dim, index);
  c.lambda_basis = *amb.basis;
  c.scale = amb.scale;
  c.mu = amb.mu;
  c.k_basis = find.k_basis;
  c.s_points = core::ClusterToSPoints(find.k_basis, amb.scale, r.cluster);
  c.beta = r.beta;
  c.expected_det_l = Rat(linalg::Det(find.k_gram));
  c.expected_delta2 = Factored::FromRat(r.delta2);
  c.check_min_norm = amb.check_min_norm;

  const core::Packing res = core::BuildPacking(c);
  CHECK(res.all_match) << c.name << ": find failed re-verification";

  const std::string path =
      EmitCertificate(c, res, amb.name, packing_kissing,
                      absl::GetFlag(FLAGS_cert_dir))
          .path;
  LOG(INFO) << "certificate written to " << path
            << " (verify with verify_main)";
}

// Searches one k. Returns the number of certified record-beating finds.
int SearchK(const lattices::Ambient &amb, const search::ShellPool &pool, int k,
            int jobs) {
  // Read once: this flag steers the whole reporting path below (GetFlag
  // locks per call).
  const bool count_kissing = absl::GetFlag(FLAGS_kissing);
  const int n = static_cast<int>(amb.basis->Rows());
  const int dim = n - k;
  const std::optional<Factored> delta2_record = base::RecordDelta2(dim);
  CHECK(delta2_record.has_value())
      << "no tabulated delta^2 record in dimension " << dim;
  std::optional<long> kissing_record;
  if (count_kissing) {
    kissing_record = base::RecordKissing(dim);
    CHECK(kissing_record.has_value())
        << "no tabulated kissing record in dimension " << dim;
  }

  search::SectionSearchOptions opts;
  opts.k = k;
  opts.iters = absl::GetFlag(FLAGS_iters);
  const std::vector<long> only = SplitLongs(absl::GetFlag(FLAGS_only_chains));
  opts.chain_indices.assign(only.begin(), only.end());
  opts.jobs = jobs;
  opts.seed = absl::GetFlag(FLAGS_seed);
  opts.final_beta_cap =
      amb.mu * Rat(absl::GetFlag(FLAGS_final_beta_cap_pct), 100);
  opts.final_max_points = absl::GetFlag(FLAGS_final_max_points);
  opts.final_clique_nodes = absl::GetFlag(FLAGS_final_clique_nodes);
  opts.t0 = absl::GetFlag(FLAGS_t0);
  opts.t1 = absl::GetFlag(FLAGS_t1);
  opts.stagnation_restart = absl::GetFlag(FLAGS_stagnation_restart);
  opts.p_swap = absl::GetFlag(FLAGS_p_swap);
  opts.top_keep = absl::GetFlag(FLAGS_top_keep);
  opts.memo_max_entries = absl::GetFlag(FLAGS_memo_max);
  opts.verbose = absl::GetFlag(FLAGS_verbose);
  opts.seeds = PublishedSeeds(amb, k);

  LOG(INFO) << std::format(
      "=== {} k = {} -> dimension {} ===\n  record delta^2 = {} (delta = "
      "{:.6g}); {} seed section(s)",
      amb.name, k, dim, delta2_record->ToString(),
      std::sqrt(delta2_record->ToDouble()), opts.seeds.size());

  search::SectionSearchResult res = search::RunSectionSearch(amb, pool, opts);

  LOG(INFO) << std::format(
      "k={}, {} proposals, {} engine evals, {} memo hits, {} degenerate, {} "
      "restarts in {:.1f} s ({:.0f} proposals/s)",
      k, res.proposals, res.evals, res.memo_hits, res.degenerate, res.restarts,
      res.seconds, res.proposals / std::max(res.seconds, 1e-9));

  // --kissing: exact packing kissing number of every kept find, from one
  // sweep of the resident complete minimal shell, then re-rank the report by
  // kissing. Each per-k thread runs its own sweep -- |ks| concurrent sweeps
  // is wasteful but simple, and one sweep is minutes against hours of search.
  std::vector<long> kiss(res.top.size(), -1); // parallel to res.top
  if (count_kissing && !res.top.empty()) {
    std::vector<search::ContactJob> jobs;
    jobs.reserve(res.top.size());
    for (const search::ScoredSection &f : res.top)
      jobs.push_back(search::MakeContactJob(
          f.k_basis, amb.scale,
          core::ClusterToSPoints(f.k_basis, amb.scale, f.cluster), amb.mu,
          f.beta));
    LOG(INFO) << std::format("k={}, counting kissing numbers of {} find(s)...",
                             k, jobs.size());
    search::ScanMinimalShell(pool, amb.num_minimal_vectors, jobs);
    for (size_t i = 0; i < jobs.size(); ++i)
      kiss[i] = search::PackingKissingNumber(jobs[i]);

    std::vector<size_t> order(res.top.size());
    for (size_t i = 0; i < order.size(); ++i)
      order[i] = i;
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
      if (kiss[a] != kiss[b])
        return kiss[a] > kiss[b];
      return res.top[a].delta2 > res.top[b].delta2;
    });
    std::vector<search::ScoredSection> top_sorted;
    std::vector<long> kiss_sorted;
    top_sorted.reserve(order.size());
    kiss_sorted.reserve(order.size());
    for (size_t i : order) {
      top_sorted.push_back(std::move(res.top[i]));
      kiss_sorted.push_back(kiss[i]);
    }
    res.top = std::move(top_sorted);
    kiss = std::move(kiss_sorted);
  }

  int beats = 0;
  const Rat delta2_rec = res.delta2_record;
  for (size_t i = 0; i < res.top.size(); ++i) {
    const search::ScoredSection &f = res.top[i];
    // Kissing comparisons are exact integers: no review band needed.
    const bool kiss_beats = count_kissing && kiss[i] > *kissing_record;
    const bool kiss_ties = count_kissing && kiss[i] == *kissing_record;
    if (i < 5 || f.beats_delta2_record || f.ties_delta2_record || kiss_beats ||
        kiss_ties) {
      std::string verdict;
      if (f.beats_delta2_record)
        verdict = "*** BEATS DELTA^2 RECORD ***";
      else if (f.ties_delta2_record)
        verdict = "ties delta^2 record";
      // Spec pitfall 3: anything within 1e-6 relative of the delta^2 record
      // needs a human eye (records entered from rounded decimals).
      const double rel = std::abs(f.delta2.get_d() / delta2_rec.get_d() - 1.0);
      if (!f.beats_delta2_record && !f.ties_delta2_record && rel < 1e-6)
        verdict = "WITHIN 1e-6 OF DELTA^2 RECORD -- needs human review";
      if (kiss_beats)
        verdict += (verdict.empty() ? "" : "; ") +
                   std::string("*** BEATS KISSING RECORD ***");
      else if (kiss_ties)
        verdict +=
            (verdict.empty() ? "" : "; ") + std::string("ties kissing record");
      if (f.truncated)
        verdict += (verdict.empty() ? "" : "; ") +
                   std::string("lower bound (guards truncated the re-score)");
      const std::string kiss_col =
          count_kissing ? std::format("kiss = {:<9} ", kiss[i]) : "";
      LOG(INFO) << std::format(
          "#{:<3} delta = {:<10.6g} s = {:<3} beta = {:<8} det = {:<8} {}{}",
          i + 1, std::sqrt(f.delta2.get_d()), f.s, f.beta.get_str(),
          linalg::Det(f.k_gram).get_str(), kiss_col, verdict);
    }
    if (f.beats_delta2_record || kiss_beats) {
      CertifyFind(amb, f, dim, *delta2_record, static_cast<int>(i),
                  count_kissing ? std::optional<long>(kiss[i]) : std::nullopt);
      ++beats;
    }
  }
  if (count_kissing && !res.top.empty())
    LOG(INFO) << std::format(
        "dimension {}: best kissing = {} vs kissing record {}", dim, kiss[0],
        *kissing_record);
  if (beats) {
    LOG(INFO) << std::format("dimension {}: {} RECORD-BEATING "
                             "find(s) certified",
                             dim, beats);
  } else {
    LOG(INFO) << std::format(
        "dimension {}: no delta^2 record beaten (best "
        "delta = {:.6g} vs delta^2 record {:.6g})",
        dim, res.top.empty() ? 0.0 : std::sqrt(res.top[0].delta2.get_d()),
        std::sqrt(delta2_rec.get_d()));
  }
  return beats;
}

} // namespace
} // namespace antipode::cli

int main(int argc, char **argv) {
  absl::SetProgramUsageMessage(
      "section_search_main [--ambient=...] [--ks=...]: stochastic search for "
      "dense cross-sections; Ctrl-C finishes in-flight chains and reports.");
  const std::vector<char *> args = absl::ParseCommandLine(argc, argv);
  const antipode::cli::ScopedLogging logging(argv[0]);
  CHECK_EQ(args.size(), size_t{1});
  // The layers are reached as //search::; the cli directive
  // picks up this file\'s own anonymous-namespace helpers.
  using namespace antipode;      // NOLINT(build/namespaces)
  using namespace antipode::cli; // NOLINT(build/namespaces)

  const std::string ambient = absl::GetFlag(FLAGS_ambient);
  LOG(INFO) << "Generating the " << ambient << " ambient...";
  const lattices::Ambient &amb = lattices::GetAmbient(ambient);

  search::ShellPoolOptions popts;
  popts.shell_norms = SplitLongs(absl::GetFlag(FLAGS_pool_norms));
  popts.cap_per_shell = absl::GetFlag(FLAGS_pool_cap_per_shell);
  popts.seed = absl::GetFlag(FLAGS_seed);
  popts.cache_dir = absl::GetFlag(FLAGS_pool_cache_dir);
  // The minimal shell comes from the disk cache (require_cache defaults on):
  // BuildShellPool CHECK-fails rather than enumerate, which would cost hours
  // here.
  LOG(INFO) << "building the " << amb.name << " pool...";
  const search::ShellPool pool = search::BuildShellPool(amb, popts);
  {
    std::string shells;
    for (const auto &sh : pool.shells())
      shells += std::format(" {}:{}", sh.norm2.get_str(), sh.end - sh.begin);
    LOG(INFO) << "pool shells (scaled norm:count):" << shells;
  }

  std::signal(SIGINT, HandleInterrupt);

  std::atomic<int> beats = 0;
  std::vector<long> ks = SplitLongs(absl::GetFlag(FLAGS_ks));
  std::vector<std::thread> threads;
  int jobs = absl::GetFlag(FLAGS_jobs);
  if (jobs == 0) {
    jobs = std::max(1u, std::thread::hardware_concurrency());
  }
  for (size_t ki = 0; ki < ks.size(); ++ki) {
    long k = ks[ki];
    const double load_ratio = 1.1;
    int jobs_per_thread = static_cast<int>(jobs * load_ratio / ks.size()) + 1;
    threads.emplace_back([&amb, &pool, k, jobs_per_thread, &beats]() {
      beats += SearchK(amb, pool, static_cast<int>(k), jobs_per_thread);
    });
  }
  for (auto &t : threads) {
    t.join();
  }
  if (beats) {
    LOG(INFO) << std::format("{} candidate(s) BEAT A RECORD -- see "
                             "packings_out/runs/, verify with verify_main",
                             beats.load());
  } else {
    LOG(INFO) << "No record beaten in this run.";
  }

  return 0;
}
