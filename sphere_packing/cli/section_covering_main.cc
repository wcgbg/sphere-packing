// An unconditional lower bound on every one-vector extension of a
// cross-section, from the covering radius of the section over its own dual.
//
// Let K be a rank-k sublattice of an integral lattice Lambda of minimum mu,
// U = span(K), V = U^perp, and put
//
//   rho^2(K) = max over y in K^# of dist(y, K)^2
//
// (the maximum is over the finitely many classes of K^#/K, so it is a finite
// computation in rank k). For every v in Lambda with pi_V(v) != 0, choosing
// x in K nearest to pi_U(v) in K -- legitimate because pi_U(v) lies in K^#,
// Lambda being integral -- gives a nonzero v - x of Lambda, whence
//
//   mu <= |v - x|^2 = |pi_V(v)|^2 + |pi_U(v) - x|^2 <= |pi_V(v)|^2 + rho^2(K),
//
//   so   |pi_V(v)|^2 >= mu - rho^2(K).
//
// With det(K + Zv) = det K * |pi_V(v)|^2 (section_dual_main), every rank-(k+1)
// section of Lambda containing K therefore has determinant at least
// det K * (mu - rho^2(K)). Unlike the dual shortest-vector computation, which
// runs in the dimension of the complement (39 to 42 here), this bound is a
// rank-k computation and holds in EVERY integral ambient of minimum mu -- so
// it does not depend on which extremal lattice is used, nor on a node budget.
//
// The computation: with D = det K and A = adj(K)'s Gram, the classes of
// K^#/K are the cosets of the row lattice of the Gram G in Z^k, a point of
// class c has squared norm (c A c^T)/D, and rho^2 is the largest over classes
// of the smallest such norm. The tool enumerates every c with c A c^T <=
// --bound * D, buckets them by class (mixed-radix index of the reduction
// modulo the Hermite form of G), and raises the bound until all D classes are
// covered, so the reported rho^2 is exact.
//
//   bazel-bin/sphere_packing/cli/section_covering_main \
//     packings_out/records/dim39-delta18/P48p-18ded443.cert.txtpb
#include "sphere_packing/base/exact.h"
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

#include <format>
#include <string>
#include <vector>

ABSL_FLAG(std::string, bound, "",
          "Initial enumeration bound on the dual squared norm (exact "
          "rational, actual units). Empty starts at mu/2 and the tool raises "
          "it until every class of K^#/K is covered.");

namespace antipode::cli {
namespace {

// Reduction of c modulo the row lattice of the Hermite form h (upper
// triangular, positive diagonal): leaves 0 <= c_i < h(i,i), one representative
// per class, and returns its mixed-radix index.
long ClassIndex(const IntMat &h, const std::vector<long> &diag, IntVec *c) {
  const long k = h.Rows();
  Int q, t;
  for (long i = 0; i < k; ++i) {
    // q = floor(c_i / h(i,i)), then c -= q * h_row_i (zero in columns < i).
    fmpz_fdiv_q(q.raw(), c->at(i), h.Entry(i, i));
    if (fmpz_is_zero(q.raw()))
      continue;
    for (long j = i; j < k; ++j) {
      fmpz_mul(t.raw(), q.raw(), h.Entry(i, j)); // t = q * h(i,j)
      fmpz_sub(c->at(j), c->at(j), t.raw());     // c_j -= t
    }
  }
  long idx = 0, radix = 1;
  for (long i = 0; i < k; ++i) {
    const long ci = fmpz_get_si(c->at(i));
    CHECK(0 <= ci && ci < diag[i]) << "class reduction out of range";
    idx += ci * radix;
    radix *= diag[i];
  }
  return idx;
}

} // namespace
} // namespace antipode::cli

int main(int argc, char **argv) {
  absl::SetProgramUsageMessage(
      "section_covering_main <cert.txtpb>...: rho^2(K) of each certificate's "
      "cross-section, and the unconditional lower bound det K * (mu - rho^2) "
      "on every rank-(k+1) section containing it.");
  const std::vector<char *> args = absl::ParseCommandLine(argc, argv);
  const antipode::cli::ScopedLogging logging(argv[0]);
  CHECK_GE(args.size(), size_t{2}) << "pass at least one certificate";
  using namespace antipode;      // NOLINT(build/namespaces)
  using namespace antipode::cli; // NOLINT(build/namespaces)

  for (size_t f = 1; f < args.size(); ++f) {
    const auto cert = core::ReadCertificate(args[f]);
    CHECK(cert.has_value()) << "cannot read " << args[f];
    const core::PackingSpec spec = core::SpecFromCertificate(*cert);
    const lattices::Ambient &amb = lattices::GetAmbient(cert->ambient());
    const long k = spec.k_basis.Rows();
    const IntMat g = linalg::ActualGram(spec.k_basis, amb.scale);
    const Int det = linalg::Det(g);
    const IntMat a = linalg::Adjugate(g);

    // The classes of K^#/K: cosets of the row lattice of G in Z^k.
    const IntMat h = linalg::HermiteBasis(g);
    CHECK_EQ(h.Rows(), k);
    std::vector<long> diag(k);
    Int classes(1);
    for (long i = 0; i < k; ++i) {
      diag[i] = fmpz_get_si(h.Entry(i, i));
      classes *= Int(diag[i]);
    }
    CHECK_EQ(classes, det) << "class count must equal det K";
    const long nclasses = det.get_si();
    LOG(INFO) << std::format(
        "{}: ambient {}, k = {}, det K = {}, {} classes in K^#/K", args[f],
        cert->ambient(), k, det.get_str(), nclasses);

    // Enumerate dual points class by class, raising the bound until every
    // class is met; then rho^2 is the largest of the per-class minima.
    // The search runs on the integral form: radius2 bounds c A c^T, so the
    // dual squared norm bound is radius2 / det and escalation stays exact.
    const Rat bound0 = absl::GetFlag(FLAGS_bound).empty()
                           ? amb.mu / Rat(2)
                           : Rat(absl::GetFlag(FLAGS_bound));
    Int radius2 = (bound0 * Rat(det)).get_num() / (bound0 * Rat(det)).get_den();
    std::vector<Int> best(nclasses);
    std::vector<bool> seen(nclasses, false);
    long covered = 0;
    for (int round = 0; covered < nclasses; ++round) {
      CHECK_LT(round, 24) << "bound escalation did not converge";
      const Rat bound(radius2, det);
      const std::vector<IntVec> pts = linalg::EnumerateGramVectors(
          a, radius2, /*one_per_pair=*/false, /*limit=*/0, /*node_budget=*/-1);
      covered = 0;
      for (long i = 0; i < nclasses; ++i)
        seen[i] = false;
      for (const IntVec &x : pts) {
        const Int q = linalg::QuadForm(a, x);
        IntVec c = x;
        const long idx = ClassIndex(h, diag, &c);
        if (!seen[idx] || q < best[idx]) {
          if (!seen[idx])
            ++covered;
          seen[idx] = true;
          best[idx] = q;
        }
      }
      if (!seen[0]) { // the zero class, minimum 0
        seen[0] = true;
        best[0] = Int(0);
        ++covered;
      }
      LOG(INFO) << std::format(
          "  bound {} ({} dual points): {} / {} classes covered",
          bound.get_str(), pts.size(), covered, nclasses);
      if (covered < nclasses) // raise the integral radius, keeping it exact
        radius2 = radius2 + radius2 / Int(4) + Int(1);
    }
    Int worst(0);
    long attaining = 0;
    for (long i = 0; i < nclasses; ++i) {
      if (worst < best[i]) {
        worst = best[i];
        attaining = 0;
      }
      if (best[i] == worst)
        ++attaining;
    }
    const Rat rho2(worst, det);
    const Rat gap = amb.mu - rho2;
    const Rat floor_det = Rat(det) * gap;
    LOG(INFO) << std::format(
        "*** rho^2(K) = {} = {:.6g} (attained by {} of {} classes); every "
        "rank-{} section containing K has det >= {} * {} = {}",
        rho2.get_str(), rho2.get_d(), attaining, nclasses, k + 1, det.get_str(),
        gap.get_str(), floor_det.get_str());
  }
  return 0;
}
