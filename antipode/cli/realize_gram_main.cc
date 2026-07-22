// Realize prescribed section Grams in an ambient and certify any find.
//
// Targets are actual (unscaled) k x k Gram matrices of candidate complements
// F; a hit is k ambient vectors with that Gram spanning a saturated section,
// whose orthogonal section L = Lambda cap span(F)^perp is then a dim n-k
// lattice packing with det L = det F (Thm 4) and min >= mu. Every hit is
// re-verified by RunConstruction, boosted by a MaximizeCluster pass (an
// antipode cluster over the same section can only improve delta^2), and
// written as a certificate for verify_main. This is how the dim-39 record
// fell: realizing the Cor. 8 S9 complement and letting the cluster pass find
// its s = 10 antipode cluster.
//
// The pool is a bounded enumeration prefix (--pool_cap) of the minimal
// shell, searched by FindSectionInPool -- fast but biased, so a MISS IS
// INCONCLUSIVE.
// The --target file holds Gram blocks: a line "k", then k rows of k integers
// (actual Gram); '#' starts a comment.
//
//   bazel run --config=opt //antipode/cli:realize_gram_main -- \
//     --ambient=P48p --target=antipode/targets/p48/cor8_s9.grams.txt \
//     --pool_cap=1000
#include "antipode/base/exact.h"
#include "antipode/base/prev_results.h"
#include "antipode/cli/logging.h"
#include "antipode/core/antipode.h"
#include "antipode/core/certificate.h"
#include "antipode/core/constructions.h"
#include "antipode/core/gram_search.h"
#include "antipode/lattices/ambients.h"
#include "antipode/linalg/lattice_ops.h"
#include "antipode/linalg/linalg.h"
#include "antipode/search/cluster_engine.h"

#include "absl/log/check.h"
#include "absl/log/log.h"
#include "gflags/gflags.h"

#include <cmath>
#include <filesystem>
#include <format>
#include <fstream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

DEFINE_string(ambient, "P48p", "Ambient lattice: Leech|P48p|P48q|P48n|P48m.");
DEFINE_string(target, "",
              "Path to a Gram-block file: a line \"k\", then k rows of k "
              "integers (actual Gram); '#' starts a comment.");
DEFINE_uint64(pool_cap, 1000,
              "One-per-pair minimal vectors enumerated for the pool "
              "(the mirrored pool is twice this).");
DEFINE_int64(cluster_max_points, 100,
             "MaximizeCluster max dual points (0 = unlimited).");
DEFINE_int64(cluster_clique_nodes, 1000,
             "MaximizeCluster clique node budget (0 = unlimited).");
DEFINE_int32(cluster_beta_cap_pct, 50, "beta cap as a percentage of mu.");
DEFINE_string(output_dir, "packings_out",
              "Certificates go to <output_dir>/candidates/.");

namespace antipode {
namespace {

struct Target {
  std::string name;
  IntMat gram; // actual units
};

// Gram-block file: "k" then k rows of k integers, repeated; '#' comments.
std::vector<Target> ReadTargetFile(const std::string &path) {
  std::ifstream in(path);
  CHECK(in.good()) << "cannot read " << path;
  std::vector<long> nums;
  std::string line;
  while (std::getline(in, line)) {
    const size_t hash = line.find('#');
    if (hash != std::string::npos)
      line.resize(hash);
    std::stringstream ss(line);
    long x = 0;
    while (ss >> x)
      nums.push_back(x);
  }
  std::vector<Target> targets;
  size_t pos = 0;
  while (pos < nums.size()) {
    const long k = nums[pos++];
    CHECK(k > 0 && pos + static_cast<size_t>(k) * k <= nums.size())
        << path << ": malformed Gram block at token " << pos - 1;
    IntMat g(k, k);
    for (long i = 0; i < k; ++i)
      for (long j = 0; j < k; ++j)
        g.Set(i, j, nums[pos++]);
    targets.push_back({std::format("k{}-{}", k, targets.size()), std::move(g)});
  }
  return targets;
}

IntMat ScaledGram(const IntMat &actual, const Int &scale) {
  IntMat g(actual.Rows(), actual.Cols());
  fmpz_mat_scalar_mul_fmpz(g.raw(), actual.raw(),
                           scale.raw()); // g = scale * actual
  return g;
}

// Realizes one target; returns true on a hit (certificate written). A false
// return is NOT a non-existence proof: the pool is a capped prefix.
bool RealizeTarget(const Ambient &amb, const std::vector<IntVec> &pool,
                   const Target &target) {
  const long k = target.gram.Rows();
  const long n = amb.basis->Rows();
  const int l = static_cast<int>(n - k);
  const Int det_target = Det(target.gram);
  LOG(INFO) << std::format("--- {} in {}: k = {}, target det = {} (dim {}) ---",
                           target.name, amb.name, k, det_target.get_str(), l);

  bool was_saturated = false;
  SectionSearchOptions opts;
  opts.saturate_hits = true;
  opts.was_saturated = &was_saturated;
  LOG(INFO) << std::format("FindSectionInPool: capped pool size = {}",
                           pool.size());
  IntMat k_basis = FindSectionInPool(pool, ScaledGram(target.gram, amb.scale),
                                     *amb.basis, opts);
  if (k_basis.Empty()) {
    LOG(INFO) << std::format("{}: no realization found (pool = {}) -- "
                             "INCONCLUSIVE under a capped pool",
                             target.name, pool.size());
    return false;
  }
  LOG(INFO) << std::format("{}: realized in capped pool (pool = {})",
                           target.name, pool.size());

  // The realized (possibly saturated -- then strictly finer) section.
  const IntMat k_gram = search::ActualSectionGram(k_basis, amb.scale);
  const Int det_k = Det(k_gram);
  if (was_saturated)
    LOG(INFO) << std::format(
        "{}: raw tuple was unsaturated; saturation has det {} (target {})",
        target.name, det_k.get_str(), det_target.get_str());
  CHECK(was_saturated ? det_k < det_target : det_k == det_target);

  const std::string name =
      std::format("{}-sec-dim{}-{}{}", amb.name, l, target.name,
                  was_saturated ? "-sat" : "");

  // The cluster pass: delta^2 over antipode sets S in K* (s = 1 included, so
  // the result is always >= the bare section's density).
  search::ClusterOptions copts;
  copts.beta_cap = amb.mu * Rat(FLAGS_cluster_beta_cap_pct, 100);
  if (auto rec = CenterDensitySqrPrevLowerBound(l); rec.has_value())
    copts.record_delta2 = *rec;
  copts.max_points = FLAGS_cluster_max_points;
  copts.max_clique_nodes = FLAGS_cluster_clique_nodes;
  const search::ClusterResult cluster =
      search::MaximizeCluster(k_gram, amb.mu, l, copts);

  Construction c = MakeSectionConstruction(
      name, *amb.basis, amb.scale, amb.mu, k_basis, Rat(det_k),
      Factored::FromRat(cluster.delta2), amb.check_min_norm);
  if (cluster.s > 1) {
    c.s_points = ClusterToSPoints(k_basis, amb.scale, cluster.cluster);
    c.beta = cluster.beta;
  }

  // Full re-verification; det_l_matches doubles as the Thm-4 cross-check
  // det L == det K (the ambient is unimodular).
  const Result res = RunConstruction(c);
  CHECK(res.ok) << name << ": find failed re-verification";

  const Certificate cert = MakeCertificate(c, res, amb.name);
  const std::string dir = FLAGS_output_dir + "/candidates";
  std::filesystem::create_directories(dir);
  const std::string path = std::format("{}/{}.cert.txtpb", dir, name);
  WriteCertificate(path, cert);

  // Prominent record verdict for every realized result. record_relation is an
  // exact comparison (MakeCertificate); the 1e-6 guard catches records entered
  // from rounded decimals -- flag those for a human, never auto-claim
  // (CLAUDE.md).
  std::string flag;
  if (cert.record_relation() == "beats")
    flag = "*** BEATS RECORD ***";
  else if (cert.record_relation() == "equals")
    flag = "ties record";
  else if (cert.record_relation().empty())
    flag = "no tabulated record";
  else { // "below"
    flag = "below record";
    if (std::abs(Rat(cert.delta2()).get_d() /
                     Rat(cert.record_delta2()).get_d() -
                 1.0) < 1e-6)
      flag = "WITHIN 1e-6 OF RECORD -- needs human review";
  }
  LOG(INFO) << std::format(
      "{}: {} (s = {}, delta^2 = {} ~ {}) -- certificate written to {} "
      "(verify with verify_main)",
      name, flag, cluster.s, cert.delta2(), cert.delta_float(), path);
  return true;
}

int Run() {
  // Parse the targets before the (expensive) ambient build fails late.
  CHECK(!FLAGS_target.empty()) << "pass --target=<Gram-block file>";
  const std::vector<Target> targets = ReadTargetFile(FLAGS_target);
  CHECK(!targets.empty()) << "no targets in " << FLAGS_target;

  const Ambient &amb = GetAmbient(FLAGS_ambient);

  // Build the pool: a bounded enumeration prefix (mirrored to closure under
  // negation) of the minimal shell, as a std::vector<IntVec> for
  // FindSectionInPool.
  // Stored minimal norm mu * scale (integral for every supported ambient).
  const Int mu_scaled = Int(amb.mu.get_num() * amb.scale / amb.mu.get_den());
  CHECK(amb.mu * amb.scale == Rat(mu_scaled)) << "mu*scale must be integral";
  LOG(INFO) << std::format(
      "enumerating a capped pool of {} minimal vectors (one per pair)...",
      FLAGS_pool_cap);
  std::vector<IntVec> half = EnumerateShortVectors(
      *amb.basis, mu_scaled, /*one_per_pair=*/true, /*limit=*/FLAGS_pool_cap);
  std::vector<IntVec> pool = half;
  for (const IntVec &v : half) {
    IntVec neg(v.size());
    _fmpz_vec_neg(neg.data(), v.data(), v.size()); // neg = -v
    pool.push_back(std::move(neg));
  }
  LOG(INFO) << "pool size = " << pool.size();

  int hits = 0;
  for (const Target &t : targets)
    hits += RealizeTarget(amb, pool, t) ? 1 : 0;
  LOG(INFO) << std::format("{} / {} targets realized", hits, targets.size());
  return 0;
}

} // namespace
} // namespace antipode

int main(int argc, char **argv) {
  gflags::ParseCommandLineFlags(&argc, &argv, true);
  const antipode::ScopedLogging logging(argv[0]);
  CHECK_EQ(argc, 1);
  return antipode::Run();
}
