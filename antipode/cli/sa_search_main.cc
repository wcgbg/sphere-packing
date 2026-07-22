// M4: stochastic section search (spec P3) -- parallel SA / basin-hopping
// chains over k-tuples of ambient vectors, k = 3..6 (dims 21-18 on Leech,
// 45-42 on P48p/P48q/P48n/P48m). Any find whose exact delta^2 beats the
// tabulated record is re-verified end-to-end through RunConstruction and
// written as a certificate for verify_main; nothing is claimed on the strength
// of the search loop alone. Keep `bazel test //antipode/...` green before
// trusting any run of this binary.
//
// Chains run open-ended until Ctrl-C (which finishes in-flight chains,
// re-scores the top list and certifies any record-beaters before exiting).
//
//   bazel run -c opt //antipode/cli:sa_search_main -- \
//     --ambient=P48n --ks=5 --pool_cap_per_shell=100000000 [--seed=S]
//
// To replay a logged "@ seed = S, chain = C" find, run only those chains:
//   ... --ks=<k> --seed=S --only_chains=C[,C2,...]
#include "antipode/base/exact.h"
#include "antipode/base/prev_results.h"
#include "antipode/cli/logging.h"
#include "antipode/core/antipode.h"
#include "antipode/core/certificate.h"
#include "antipode/core/constructions.h"
#include "antipode/lattices/ambients.h"
#include "antipode/lattices/p48pq.h"
#include "antipode/linalg/linalg.h"
#include "antipode/search/cluster_engine.h"
#include "antipode/search/pools.h"
#include "antipode/search/sa_search.h"

#include "absl/log/check.h"
#include "absl/log/log.h"
#include "gflags/gflags.h"

#include <cmath>
#include <csignal>
#include <cstdint>
#include <filesystem>
#include <format>
#include <map>
#include <optional>
#include <sstream>
#include <string>
#include <thread>
#include <unistd.h>
#include <utility>
#include <vector>

DEFINE_string(ambient, "Leech",
              "Ambient lattice: Leech, P48p, P48q, P48n or P48m.");
DEFINE_string(ks, "3,4,5,6",
              "Comma-separated section dimensions k to search (dim = n - k).");
DEFINE_int64(iters, 20000, "Proposed moves per chain.");
DEFINE_string(only_chains, "",
              "Comma-separated chain indices to run (the values printed in "
              "'chain = N' log lines), in parallel across --jobs workers; "
              "applies to each k in --ks. Empty = run open-ended chains "
              "0, 1, 2, ... until Ctrl-C. Replays a logged find "
              "without paying for the chains before it (sampled deep pool "
              "shells are rebuilt per process, so a replay is exact only up "
              "to the chain's first swap from a sampled shell).");
DEFINE_int32(jobs, 0,
             "Worker threads running the parallel chains (0 = hardware "
             "concurrency). --jobs=1 runs the chains serially.");
DEFINE_uint64(seed, 1, "Master RNG seed.");
DEFINE_int32(final_beta_cap_pct, 50,
             "Beta cap for the exact re-score of the top sections (and for "
             "certification).");
DEFINE_int64(final_max_points, 10000,
             "Dual-point guard for the final re-score / certification.");
DEFINE_int64(final_clique_nodes, 2000000,
             "Max-clique node budget for the final re-score / certification.");
DEFINE_string(pool_norms, "",
              "Comma-separated actual norms of the pool shells (first = mu). "
              "Empty = ambient default: Leech 4,6,8; P48 6,8,10. The minimal "
              "shell is always COMPLETE (196560 for Leech; 52416000 rows / "
              "2.5 GB packed for P48, streamed, count-CHECKed against the "
              "known kissing number and cached in --pool_cache_dir -- the "
              "first P48 run pays hours of enumeration, later runs load in "
              "seconds).");
DEFINE_string(pool_cache_dir, "packings_out/pool_cache",
              "Directory for the packed minimal-shell disk cache (only a "
              "complete shell is cached; \"\" disables).");
DEFINE_uint64(pool_cap_per_shell, 1'000'000,
              "Cap on each sampled deeper pool shell.");
DEFINE_int32(top_keep, 8, "Distinct best sections kept per k.");
DEFINE_uint64(memo_max, 2'000'000,
              "Cap on resident score-memo entries per k (0 = unbounded). "
              "The memo is a cache only: eviction re-evaluates a revisited "
              "section, never changes a result. The cap is what lets the "
              "open-ended run hold steady memory instead "
              "of OOMing after hours.");
DEFINE_int64(stagnation_restart, 500,
             "Restart a chain after this many proposals without improvement.");
DEFINE_double(t0, 1.0, "Initial SA temperature (log delta^2 units).");
DEFINE_double(t1, 0.02, "Final SA temperature.");
DEFINE_double(p_swap, 0.6, "Probability of a pool-swap move (vs perturb).");
DEFINE_string(output_dir, "packings_out",
              "Record-beating certificates go to <dir>/candidates/.");
DEFINE_bool(build_pool_only, false,
            "Build the vector pool and exit without searching. Use to pre-pay "
            "the complete P48 minimal-shell enumeration (hours) and populate "
            "--pool_cache_dir once per machine; the search runs later load "
            "the cache in seconds.");
DEFINE_bool(verbose, false, "Progress lines on new bests and chain ends.");

namespace antipode {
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
const std::vector<Construction> &PublishedConstructions(const Ambient &amb) {
  static std::map<std::string, std::vector<Construction>> cache;
  auto [it, inserted] = cache.try_emplace(amb.name);
  if (inserted) {
    std::vector<Construction> &out = it->second;
    if (amb.name == "Leech") {
      out.push_back(MakeV20());
      out.push_back(MakeV22());
      for (Construction &c : MakeLeechSections())
        out.push_back(std::move(c));
    } else if (amb.name == "P48p" || amb.name == "P48q") {
      // Rebuild the P48Lattice view of the cached ambient (one basis copy).
      P48Lattice p48{amb.name, *amb.basis, amb.scale};
      for (Construction &c : MakeP48Sections(p48))
        out.push_back(std::move(c));
      if (amb.name == "P48p") {
        for (Construction &c : MakeNewP48Sections(p48))
          out.push_back(std::move(c));
        // M9: the Cor. 8 complements (k = 5..9) -- record-basin seeds for
        // both objectives in dims 39-43.
        for (Construction &c : MakeCor8P48Sections(p48))
          out.push_back(std::move(c));
      }
    } // P48n/P48m: no published antipode sections exist; chains cold-start.
  }
  return it->second;
}

// Published section bases of rank k in this ambient, as SA seeds.
std::vector<IntMat> PublishedSeeds(const Ambient &amb, int k) {
  std::vector<IntMat> seeds;
  for (const Construction &c : PublishedConstructions(amb))
    if (c.k_basis.Rows() == k)
      seeds.push_back(c.k_basis);
  return seeds;
}

// Re-verifies a record-beating find end-to-end and writes its certificate.
void CertifyFind(const Ambient &amb, const search::SaFind &find, int dim,
                 const Factored &record, int index) {
  // Mirror the final-pass engine options exactly so the deterministic re-run
  // reproduces the find (a truncated lower bound included).
  search::ClusterOptions copts;
  copts.beta_cap = find.scored_beta_cap;
  copts.record_delta2 = record;
  copts.max_points = FLAGS_final_max_points;
  copts.max_clique_nodes = FLAGS_final_clique_nodes;
  const search::ClusterResult r =
      search::MaximizeCluster(find.k_gram, amb.mu, dim, copts);
  CHECK(r.delta2 == find.delta2) << "engine re-run disagreed with the search";

  Construction c;
  c.name = std::format("{}-sa-dim{}-{}", amb.name, dim, index);
  c.lambda_basis = *amb.basis;
  c.scale = amb.scale;
  c.mu = amb.mu;
  c.k_basis = find.k_basis;
  c.s_points = ClusterToSPoints(find.k_basis, amb.scale, r.cluster);
  c.beta = r.beta;
  c.expected_det_l = Rat(Det(find.k_gram));
  c.expected_delta2 = Factored::FromRat(r.delta2);
  c.expected_kissing = -1;
  c.check_min_norm = amb.check_min_norm;

  const Result res = RunConstruction(c);
  CHECK(res.ok) << c.name << ": find failed re-verification";

  const std::string dir = FLAGS_output_dir + "/candidates";
  std::filesystem::create_directories(dir);
  const std::string path = std::format("{}/{}.cert.txtpb", dir, c.name);
  WriteCertificate(path, MakeCertificate(c, res, amb.name));
  LOG(INFO) << "certificate written to " << path
            << " (verify with verify_main)";
}

// Searches one k. Returns the number of certified record-beating finds.
int SearchK(const Ambient &amb, const search::VectorPool &pool, int k,
            int jobs) {
  const int n = static_cast<int>(amb.basis->Rows());
  const int dim = n - k;
  const std::optional<Factored> record = CenterDensitySqrPrevLowerBound(dim);
  CHECK(record.has_value()) << "no tabulated record in dimension " << dim;

  search::SaOptions opts;
  opts.k = k;
  opts.iters = FLAGS_iters;
  const std::vector<long> only = SplitLongs(FLAGS_only_chains);
  opts.chain_indices.assign(only.begin(), only.end());
  opts.jobs = jobs;
  opts.seed = FLAGS_seed;
  opts.final_beta_cap = amb.mu * Rat(FLAGS_final_beta_cap_pct, 100);
  opts.final_max_points = FLAGS_final_max_points;
  opts.final_clique_nodes = FLAGS_final_clique_nodes;
  opts.t0 = FLAGS_t0;
  opts.t1 = FLAGS_t1;
  opts.stagnation_restart = FLAGS_stagnation_restart;
  opts.p_swap = FLAGS_p_swap;
  opts.top_keep = FLAGS_top_keep;
  opts.memo_max_entries = FLAGS_memo_max;
  opts.verbose = FLAGS_verbose;
  opts.seeds = PublishedSeeds(amb, k);

  LOG(INFO) << std::format(
      "=== {} k = {} -> dimension {} ===\n  record delta^2 = {} (delta = "
      "{:.6g}); {} seed section(s)",
      amb.name, k, dim, record->ToString(), std::sqrt(record->ToDouble()),
      opts.seeds.size());

  const search::SaResult res = search::RunSaSearch(amb, pool, opts);

  LOG(INFO) << std::format(
      "k={}, {} proposals, {} engine evals, {} memo hits, {} degenerate, {} "
      "restarts in {:.1f} s ({:.0f} proposals/s)",
      k, res.proposals, res.evals, res.memo_hits, res.degenerate, res.restarts,
      res.seconds, res.proposals / std::max(res.seconds, 1e-9));

  int beats = 0;
  const Rat rec = res.record;
  for (size_t i = 0; i < res.top.size(); ++i) {
    const search::SaFind &f = res.top[i];
    if (i < 5 || f.beats_record || f.ties_record) {
      std::string flag;
      if (f.beats_record)
        flag = "*** BEATS RECORD ***";
      else if (f.ties_record)
        flag = "ties record";
      // Spec pitfall 3: anything within 1e-6 relative of the record needs a
      // human eye (records entered from rounded decimals).
      const double rel = std::abs(f.delta2.get_d() / rec.get_d() - 1.0);
      if (!f.beats_record && !f.ties_record && rel < 1e-6)
        flag = "WITHIN 1e-6 OF RECORD -- needs human review";
      if (f.truncated)
        flag += (flag.empty() ? "" : "; ") +
                std::string("lower bound (guards truncated the re-score)");
      LOG(INFO) << std::format(
          "#{:<3} delta = {:<10.6g} s = {:<3} beta = {:<8} det = {:<8} {}",
          i + 1, std::sqrt(f.delta2.get_d()), f.s, f.beta.get_str(),
          Det(f.k_gram).get_str(), flag);
    }
    if (f.beats_record) {
      CertifyFind(amb, f, dim, *record, static_cast<int>(i));
      ++beats;
    }
  }
  if (beats) {
    LOG(INFO) << std::format("dimension {}: {} RECORD-BEATING "
                             "find(s) certified",
                             dim, beats);
  } else {
    LOG(INFO) << std::format(
        "dimension {}: no record beaten (best "
        "delta = {:.6g} vs record {:.6g})",
        dim, res.top.empty() ? 0.0 : std::sqrt(res.top[0].delta2.get_d()),
        std::sqrt(rec.get_d()));
  }
  return beats;
}

} // namespace
} // namespace antipode

int main(int argc, char **argv) {
  gflags::ParseCommandLineFlags(&argc, &argv, true);
  const antipode::ScopedLogging logging(argv[0]);
  CHECK_EQ(argc, 1);
  using namespace antipode;

  LOG(INFO) << "Generating the " << FLAGS_ambient << " ambient...";
  const Ambient &amb = GetAmbient(FLAGS_ambient);

  search::PoolOptions popts;
  popts.shell_norms = SplitLongs(FLAGS_pool_norms);
  popts.cap_per_shell = FLAGS_pool_cap_per_shell;
  popts.seed = FLAGS_seed;
  popts.cache_dir = FLAGS_pool_cache_dir;
  LOG(INFO) << "building the " << amb.name << " pool...";
  const search::VectorPool pool = search::BuildPool(amb, popts);
  {
    std::string shells;
    for (const auto &sh : pool.shells())
      shells += std::format(" {}:{}", sh.norm2.get_str(), sh.end - sh.begin);
    LOG(INFO) << "pool shells (scaled norm:count):" << shells;
  }
  if (FLAGS_build_pool_only) {
    LOG(INFO) << std::format(
        "Pool built for {}: {} vectors in {} shells; no search requested "
        "(--build_pool_only).",
        amb.name, pool.size(), pool.shells().size());
    return 0;
  }

  std::signal(SIGINT, HandleInterrupt);

  std::atomic<int> beats = 0;
  std::vector<long> ks = SplitLongs(FLAGS_ks);
  std::vector<std::thread> threads;
  int jobs = FLAGS_jobs;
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
                             "candidates/, verify with verify_main",
                             beats.load());
  } else {
    LOG(INFO) << "No record beaten in this run.";
  }

  return 0;
}
