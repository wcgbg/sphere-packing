// Numerical shortest-vector cross-check in the dual of a section's complement.
//
// Let K be a saturated rank-k section of a unimodular ambient Lambda and
// L = Lambda cap span(K)^perp its complement, V = span(L). Extending K by a
// vector v of Lambda multiplies the determinant by the squared norm of the
// projection: det(K + Zv) = det K * |pi_V(v)|^2 (Schur complement), and the
// saturation of K + Zv can only be finer. Because Lambda is unimodular and K
// saturated, pi_V(Lambda) = L^*, the full dual of L. Hence
//
//   min over rank-(k+1) sections containing K of det = det K * mu(L^*),
//
// so the whole question is one shortest-vector problem in L^* -- and, unlike a
// sweep of the ambient's minimal shell, it sees extension vectors of every
// norm (a long v whose projection is short is exactly what a shell sweep
// misses). With D = det L = det K and A = adj(G_L), the
// dual norms are (x^T A x)/D for integer x, so the search runs on the integer
// Gram A. Norms are exact, but the enumeration uses floating-point pruning:
// a reported vector bounds mu(L*) from above, and absence is not certified.
// section_covering_main supplies the independent exact lower bound.
//
// The tool reduces A (Gram-space BKZ), reports the shortest dual vectors it
// finds, and for each prints the resulting section determinant det K * |w|^2
// and the s = 1 center density of the dimension-(l-1) packing it gives,
// against the tabulated record.
//
//   bazel-bin/sphere_packing/cli/section_dual_main \
//     packings_out/records/dim39-delta18/P48p-18ded443.cert.txtpb
#include "sphere_packing/base/exact.h"
#include "sphere_packing/base/published_records.h"
#include "sphere_packing/cli/logging.h"
#include "sphere_packing/core/certificate.h"
#include "sphere_packing/core/packing.h"
#include "sphere_packing/lattices/ambients.h"
#include "sphere_packing/linalg/lattice_ops.h"
#include "sphere_packing/linalg/linalg.h"

#include "absl/flags/flag.h"
#include "absl/flags/parse.h"
#include "absl/flags/usage.h"
#include "absl/log/check.h"
#include "absl/log/log.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <format>
#include <string>
#include <vector>

ABSL_FLAG(std::string, bound, "",
          "Enumerate dual vectors of squared norm <= this exact rational "
          "(actual units). Empty = the smallest diagonal entry of the reduced "
          "dual Gram, i.e. the best extension the reduction itself exhibits.");
ABSL_FLAG(int64_t, node_budget, 200000000,
          "Enumeration node budget (-1 = unlimited). Results are upper bounds "
          "on mu(L*) even without an early stop: pruning is numerical.");
// NOTE: EnumerateGramVectorsFloat counts PRE-filter leaves against `limit`, so
// a positive limit can consume a float artifact and hide a genuinely short
// vector. Even limit = 0 does not certify completeness; this flag is only
// an additional early stop for exploratory runs.
ABSL_FLAG(int64_t, limit, 0,
          "Stop after this many candidate leaves (0 = no leaf limit). "
          "Results remain numerical with either setting.");

namespace antipode::cli {
namespace {

// s = 1 center density of the dim-l packing of a section of determinant det.
double Delta(const Rat &mu, int l, const Rat &det) {
  return std::sqrt((RPow(mu / Rat(4), l) / det).get_d());
}

} // namespace
} // namespace antipode::cli

int main(int argc, char **argv) {
  absl::SetProgramUsageMessage(
      "section_dual_main <cert.txtpb>: the best one-vector extension of the "
      "certificate's cross-section, via a shortest-vector search in the dual "
      "of its complement.");
  const std::vector<char *> args = absl::ParseCommandLine(argc, argv);
  const antipode::cli::ScopedLogging logging(argv[0]);
  CHECK_EQ(args.size(), size_t{2}) << "pass exactly one certificate";
  using namespace antipode;      // NOLINT(build/namespaces)
  using namespace antipode::cli; // NOLINT(build/namespaces)

  const auto cert = core::ReadCertificate(args[1]);
  CHECK(cert.has_value()) << "cannot read " << args[1];
  const core::PackingSpec spec = core::SpecFromCertificate(*cert);
  const lattices::Ambient &amb = lattices::GetAmbient(cert->ambient());
  const long k = spec.k_basis.Rows();
  const int l = static_cast<int>(amb.basis->Rows() - k);
  LOG(INFO) << std::format("{}: ambient {}, k = {}, dim l = {}", args[1],
                           cert->ambient(), k, l);

  // L = Lambda cap span(K)^perp, its actual Gram, and the integral dual form
  // A = adj(G_L): dual squared norms are (x^T A x) / det.
  const IntMat l_basis = linalg::IntersectOrthogonal(*amb.basis, spec.k_basis);
  CHECK_EQ(l_basis.Rows(), l);
  const IntMat g_l = linalg::ActualGram(l_basis, amb.scale);
  const Int det = linalg::Det(g_l);
  LOG(INFO) << std::format("det L = det K = {}", det.get_str());
  const IntMat a = linalg::Adjugate(g_l);

  LOG(INFO) << "reducing the dual Gram (BKZ in Gram space)...";
  const IntMat ared = linalg::ReduceGramWithTransform(a);
  Int best = ared(0, 0);
  for (long i = 1; i < l; ++i)
    best = std::min(best, ared(i, i),
                    [](const Int &x, const Int &y) { return x < y; });
  LOG(INFO) << std::format(
      "reduced dual Gram: smallest diagonal {} => |pi_V(v)|^2 = {} = {:.6g}",
      best.get_str(), Rat(best, det).get_str(), Rat(best, det).get_d());

  const std::string bound_flag = absl::GetFlag(FLAGS_bound);
  const Rat bound = bound_flag.empty() ? Rat(best, det) : Rat(bound_flag);
  Int radius2 = (bound * Rat(det)).get_num(); // floor: bound * det is exact
  CHECK((bound * Rat(det)).get_den() == Int(1))
      << "--bound * det L must be an integer";
  const int64_t limit = absl::GetFlag(FLAGS_limit);
  LOG(INFO) << std::format(
      "enumerating dual vectors with |w|^2 <= {} (x^T A x <= {}){}...",
      bound.get_str(), radius2.get_str(),
      limit > 0 ? " -- WARNING: --limit > 0 is not sound, an empty result "
                  "proves nothing"
                : "");
  bool exhausted = false;
  const std::vector<IntVec> hits = linalg::EnumerateGramVectorsFloat(
      ared, radius2, /*one_per_pair=*/true, static_cast<size_t>(limit),
      absl::GetFlag(FLAGS_node_budget), &exhausted);
  LOG(INFO) << std::format("{} dual vector(s) found{}", hits.size(),
                           exhausted ? " (NODE BUDGET EXHAUSTED: the minimum "
                                       "below is an upper bound on mu(L*))"
                                     : "");
  LOG(INFO) << "numerical cross-check only: exact leaf norms do not certify "
               "enumeration completeness";

  const auto rec = base::RecordDelta2(l - 1);
  const double rec_delta = rec.has_value() ? std::sqrt(rec->ToDouble()) : 0.0;
  Rat best_norm;
  for (const IntVec &x : hits) {
    const Rat norm(linalg::QuadForm(ared, x), det);
    if (best_norm == Rat(0) || norm < best_norm)
      best_norm = norm;
  }
  if (hits.empty()) {
    LOG(INFO) << std::format(
        "no dual vector of squared norm <= {} was found; this numerical run "
        "does not certify a lower bound",
        bound.get_str());
    return 0;
  }
  const Rat new_det = Rat(det) * best_norm;
  const double new_delta = Delta(amb.mu, l - 1, new_det);
  LOG(INFO) << std::format("*** mu(L*) <= {} = {:.6g} => candidate rank-{} "
                           "extension det {} => dim {} "
                           "delta = {:.6g} vs record {:.6g}{}",
                           best_norm.get_str(), best_norm.get_d(), k + 1,
                           new_det.get_str(), l - 1, new_delta, rec_delta,
                           new_delta > rec_delta ? "  *** BEATS RECORD ***"
                                                 : "");
  return 0;
}
