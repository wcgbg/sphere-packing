// Antipode-cluster search over a prescribed complement section: build the
// section, run MaximizeCluster over its dual, certify the result.
//
// Targets are actual (unscaled) k x k Gram matrices of candidate complements
// F; the section is k ambient vectors with that Gram spanning a saturated
// section, whose orthogonal section L = Lambda cap span(F)^perp is a dim n-k
// lattice packing with det L = det F (Thm 4) and min >= mu. The section is
// obtained either as the closed-form ls71-frame basis (the default) or by
// pool realization (--realize). Either way the result is
// re-verified by BuildPacking, boosted by the MaximizeCluster pass (an
// antipode cluster over the section can only improve delta^2), and written
// as a certificate for verify_main. This is how the dim-39 record fell: the
// cluster pass over the Cor. 8 S9 section finds its s = 10 antipode cluster.
//
// --target names a closed-form Cor. 8-style complement series
// (constructions.h): A<k>, D<k>, or S<k> for sqrt(3)A_k, sqrt(3)D_k, or
// S_k = <sqrt(3)D_{k-1}, v*>.
// By default (--realize=false) there is no search at all: the section is the
// closed-form ls71-frame basis itself (the canonical embedding
// MakeCs82Cor8Sections uses; P48p only, domains A 1..14, D 2..15,
// S 3..13), and only the MaximizeCluster pass and certification run.
// With --realize the section is instead realized from the target Gram alone
// by FindSectionInPool over a bounded enumeration prefix (--pool_cap) of the
// minimal shell -- fast but biased, so a MISS IS INCONCLUSIVE. That route
// needs no ls71 frame, so it runs in any ambient.
//
//   bazel run --config=opt //sphere_packing/cli:section_cluster_main -- \
//     --ambient=P48p --target=S9                          # closed form
//   bazel run --config=opt //sphere_packing/cli:section_cluster_main -- \
//     --ambient=P48q --target=S9 --realize --pool_cap=1000
#include "sphere_packing/base/exact.h"
#include "sphere_packing/base/published_records.h"
#include "sphere_packing/cli/logging.h"
#include "sphere_packing/core/certificate.h"
#include "sphere_packing/core/cs82_cor8.h"
#include "sphere_packing/core/packing.h"
#include "sphere_packing/core/realize_section.h"
#include "sphere_packing/core/section_spec.h"
#include "sphere_packing/lattices/ambients.h"
#include "sphere_packing/linalg/lattice_ops.h"
#include "sphere_packing/linalg/linalg.h"
#include "sphere_packing/search/cluster_engine.h"

#include "absl/flags/flag.h"
#include "absl/flags/parse.h"
#include "absl/flags/usage.h"
#include "absl/log/check.h"
#include "absl/log/log.h"

#include <cmath>
#include <cstdint>
#include <filesystem>
#include <format>
#include <string>
#include <utility>
#include <vector>

ABSL_FLAG(std::string, ambient, "P48p",
          "Ambient lattice: Leech|P48p|P48q|P48n|P48m.");
ABSL_FLAG(std::string, target, "",
          "Complement series to realize: A<k>, D<k>, or S<k> (e.g. A1, "
          "D5, S9), resolved through the closed-form Cor. 8 complement "
          "Grams Cs82Cor8{An,Dn,Sn}ComplementGram.");
ABSL_FLAG(bool, realize, false,
          "Realize the target by pool search. With --realize=false, use "
          "the closed-form ls71-frame basis directly (the canonical "
          "embedding of MakeCs82Cor8Sections; P48p only) and run only "
          "the MaximizeCluster pass.");
ABSL_FLAG(uint64_t, pool_cap, 1000,
          "One-per-pair minimal vectors enumerated for the pool "
          "(the mirrored pool is twice this).");
ABSL_FLAG(int64_t, cluster_max_points, 100,
          "MaximizeCluster max dual points (0 = unlimited).");
ABSL_FLAG(int64_t, cluster_clique_nodes, 1000,
          "MaximizeCluster clique node budget (0 = unlimited).");
ABSL_FLAG(int32_t, cluster_beta_cap_pct, 50, "beta cap as a percentage of mu.");
ABSL_FLAG(std::string, cert_dir, "packings_out/runs",
          "Directory the certificate is written to (scratch; the curated "
          "copies live in packings_out/records/).");

namespace antipode::cli {
namespace {

struct Target {
  std::string name;
  IntMat gram; // actual units
};

// Series-name target: 'A', 'D', or 'S' followed by k, resolved through the
// closed-form Cor. 8 complement Grams (constructions.h). The domains are the
// paper-frame bounds -- wider than the corollary's own chain (A1-3, D4-7,
// S7-10); any in-domain k is a legitimate realization target.
Target ParseTarget(const std::string &s) {
  CHECK(s.size() >= 2 &&
        s.find_first_not_of("0123456789", 1) == std::string::npos)
      << "--target must be A<k>, D<k>, or S<k> (e.g. A1, D5, S9), got: " << s;
  const int k = std::stoi(s.substr(1));
  switch (s[0]) {
  case 'A':
    CHECK(1 <= k && k <= 14) << "--target A<k>: k must be 1..14, got " << s;
    return {s, core::Cs82Cor8AnGram(k)};
  case 'D':
    CHECK(2 <= k && k <= 15) << "--target D<k>: k must be 2..15, got " << s;
    return {s, core::Cs82Cor8DnGram(k)};
  case 'S':
    CHECK(3 <= k && k <= 16) << "--target S<k>: k must be 3..16, got " << s;
    return {s, core::Cs82Cor8SnGram(k)};
  default:
    LOG(FATAL) << "--target must start with A, D, or S, got: " << s;
  }
}

// The closed-form ls71-frame basis of the series (--realize=false): the
// canonical embedding MakeCs82Cor8Sections is built from. Narrower
// domains than the Grams (constructions.h); the basis CHECKs them.
IntMat ClosedFormBasis(const std::string &s) {
  const int k = std::stoi(s.substr(1));
  switch (s[0]) {
  case 'A':
    return core::Cs82Cor8AnBasis(k);
  case 'D':
    return core::Cs82Cor8DnBasis(k);
  default: // 'S' -- ParseTarget already rejected other letters
    return core::Cs82Cor8SnBasis(k);
  }
}

IntMat ScaledGram(const IntMat &actual, const Int &scale) {
  IntMat g(actual.Rows(), actual.Cols());
  fmpz_mat_scalar_mul_fmpz(g.raw(), actual.raw(),
                           scale.raw()); // g = scale * actual
  return g;
}

// Builds the target section, runs the cluster pass, and certifies; returns
// true when a certificate was written. A false return (realization miss) is
// NOT a non-existence proof: the pool is a capped prefix.
bool ClusterTarget(const lattices::Ambient &amb,
                   const std::vector<IntVec> &pool, const Target &target) {
  const bool realize = absl::GetFlag(FLAGS_realize);
  const long k = target.gram.Rows();
  const long n = amb.basis->Rows();
  const int l = static_cast<int>(n - k);
  const Int det_target = linalg::Det(target.gram);
  LOG(INFO) << std::format("--- {} in {}: k = {}, target det = {} (dim {}) ---",
                           target.name, amb.name, k, det_target.get_str(), l);

  bool was_saturated = false;
  IntMat k_basis;
  if (realize) {
    core::RealizeOptions opts;
    opts.saturate_hits = true;
    opts.was_saturated = &was_saturated;
    LOG(INFO) << std::format("FindSectionInPool: capped pool size = {}",
                             pool.size());
    k_basis = core::FindSectionInPool(pool, ScaledGram(target.gram, amb.scale),
                                      *amb.basis, opts);
    if (k_basis.Empty()) {
      LOG(INFO) << std::format("{}: no realization found (pool = {}) -- "
                               "INCONCLUSIVE under a capped pool",
                               target.name, pool.size());
      return false;
    }
    LOG(INFO) << std::format("{}: realized in capped pool (pool = {})",
                             target.name, pool.size());
  } else {
    k_basis = ClosedFormBasis(target.name);
    CHECK(linalg::Gram(k_basis) == ScaledGram(target.gram, amb.scale))
        << target.name << ": closed-form basis has the wrong Gram matrix";
    LOG(INFO) << std::format("{}: closed-form ls71-frame basis (no search)",
                             target.name);
  }

  // The realized (possibly saturated -- then strictly finer) section.
  const IntMat k_gram = linalg::ActualGram(k_basis, amb.scale);
  const Int det_k = linalg::Det(k_gram);
  if (was_saturated)
    LOG(INFO) << std::format(
        "{}: raw tuple was unsaturated; saturation has det {} (target {})",
        target.name, det_k.get_str(), det_target.get_str());
  CHECK(was_saturated ? det_k < det_target : det_k == det_target);

  std::string name = std::format("{}-sec-dim{}-{}-realize{:d}", amb.name, l,
                                 target.name, realize);
  if (was_saturated)
    name += "-sat";

  // The cluster pass: delta^2 over antipode sets S in K* (s = 1 included, so
  // the result is always >= the bare section's density).
  search::ClusterOptions copts;
  copts.beta_cap = amb.mu * Rat(absl::GetFlag(FLAGS_cluster_beta_cap_pct), 100);
  if (auto rec = base::RecordDelta2(l); rec.has_value())
    copts.record_delta2 = *rec;
  copts.max_points = absl::GetFlag(FLAGS_cluster_max_points);
  copts.max_clique_nodes = absl::GetFlag(FLAGS_cluster_clique_nodes);
  const search::ClusterResult cluster =
      search::MaximizeCluster(k_gram, amb.mu, l, copts);

  core::PackingSpec c = core::MakeBareSectionSpec(
      name, *amb.basis, amb.scale, amb.mu, k_basis, Rat(det_k),
      Factored::FromRat(cluster.delta2), amb.check_min_norm);
  if (cluster.s > 1) {
    c.s_points = core::ClusterToSPoints(k_basis, amb.scale, cluster.cluster);
    c.beta = cluster.beta;
  }

  // Full re-verification; det_l_matches doubles as the Thm-4 cross-check
  // det L == det K (the ambient is unimodular).
  const core::Packing res = core::BuildPacking(c);
  CHECK(res.all_match) << name << ": find failed re-verification";

  const Certificate cert = core::MakeCertificate(c, res, amb.name);
  const std::string dir = absl::GetFlag(FLAGS_cert_dir);
  std::filesystem::create_directories(dir);
  const std::string path =
      std::format("{}/{}.cert.txtpb", dir, core::CertificateBasename(cert));
  core::WriteCertificate(path, cert);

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
  // Parse the target before the (expensive) ambient build fails late.
  const std::string target_name = absl::GetFlag(FLAGS_target);
  CHECK(!target_name.empty()) << "pass --target=A<k>|D<k>|S<k>";
  const Target target = ParseTarget(target_name);

  const bool realize = absl::GetFlag(FLAGS_realize);
  const std::string ambient = absl::GetFlag(FLAGS_ambient);
  CHECK(realize || ambient == "P48p")
      << "--realize=false uses the ls71 frame, which is P48p-specific";
  const lattices::Ambient &amb = lattices::GetAmbient(ambient);

  // Build the pool: a bounded enumeration prefix (mirrored to closure under
  // negation) of the minimal shell, as a std::vector<IntVec> for
  // FindSectionInPool. Skipped entirely with --realize=false.
  // Stored minimal norm mu * scale (integral for every supported ambient).
  std::vector<IntVec> pool;
  if (realize) {
    const uint64_t pool_cap = absl::GetFlag(FLAGS_pool_cap);
    const Int mu_scaled = lattices::ScaledMinNorm(amb);
    LOG(INFO) << std::format(
        "enumerating a capped pool of {} minimal vectors (one per pair)...",
        pool_cap);
    std::vector<IntVec> half = linalg::EnumerateShortVectors(
        *amb.basis, mu_scaled, /*one_per_pair=*/true, /*limit=*/pool_cap);
    pool = half;
    for (const IntVec &v : half) {
      IntVec neg(v.size());
      _fmpz_vec_neg(neg.data(), v.data(), v.size()); // neg = -v
      pool.push_back(std::move(neg));
    }
    LOG(INFO) << "pool size = " << pool.size();
  }

  ClusterTarget(amb, pool, target);
  return 0;
}

} // namespace
} // namespace antipode::cli

int main(int argc, char **argv) {
  absl::SetProgramUsageMessage(
      "section_cluster_main --target=A<k>|D<k>|S<k> [--ambient=...] "
      "[--realize]: antipode-cluster pass over a prescribed complement "
      "section.");
  const std::vector<char *> args = absl::ParseCommandLine(argc, argv);
  const antipode::cli::ScopedLogging logging(argv[0]);
  CHECK_EQ(args.size(), size_t{1});
  return antipode::cli::Run();
}
