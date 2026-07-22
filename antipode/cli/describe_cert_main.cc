// Prints the paper-facing data of an antipode certificate, recomputing every
// number in exact arithmetic: the actual (unscaled) section Gram K and det K,
// the exact pairwise squared-distance matrix of S = {0} u cluster rows (via
// the adjugate trick, cross-checked against the ambient-coordinate S points),
// the factored delta^2, and -- when the cluster matrix is unimodular, i.e. S
// is {0} plus a basis of M = K* -- the simplex presentation: the section Gram
// K' in the basis dual to S and the integer dual Gram det*K'^-1, with the
// Wang25 Theorem-2 conditions checked. Also prints the k x n integer
// coefficient rows of the section w.r.t. the ambient's construction basis
// (for P48n/P48m the rows of the basis are the catalogue basis vectors, so
// the coefficients are a frame-independent embedding witness against the
// published catalogue Gram, which is re-verified here).
//
//   bazel run -c opt //antipode/cli:describe_cert_main -- <cert.txtpb> ...
#include "antipode/base/exact.h"
#include "antipode/base/prev_results.h"
#include "antipode/core/antipode.h"
#include "antipode/cli/logging.h"
#include "antipode/core/certificate.h"
#include "antipode/lattices/ambients.h"
#include "antipode/lattices/p48nm.h"
#include "antipode/linalg/lattice_ops.h"
#include "antipode/linalg/linalg.h"

#include "absl/log/check.h"
#include "absl/log/log.h"

#include <cmath>
#include <iostream>
#include <string>

namespace antipode {
namespace {

// S as integer dual coordinates: row 0 is the implicit origin, rows 1..s-1
// are the certificate's cluster rows.
IntMat ClusterWithOrigin(const IntMat &cluster) {
  const long k = cluster.Cols();
  IntMat y(cluster.Rows() + 1, k);
  for (long i = 0; i < cluster.Rows(); ++i)
    y.SetRow(i + 1, cluster.RowVec(i));
  return y;
}

void Describe(const std::string &path) {
  auto cert = ReadCertificate(path);
  CHECK(cert.has_value()) << path << ": malformed certificate";
  Construction c = ConstructionFromCertificate(*cert);
  Result r = RunConstruction(c);
  CHECK(r.ok) << path << ": construction re-verification failed";

  const long k = c.k_basis.Rows();
  const long s = cert->s();
  const Rat beta(cert->beta());
  const IntMat cluster = MatFromProto(cert->cluster());
  std::cout << "==== " << path << " ====\n";
  std::cout << "ambient " << cert->ambient() << ", dim " << cert->dim()
            << ", k " << k << ", s " << s << ", beta " << beta << "\n";

  // Actual section Gram K: Gram(k_basis) is in scaled units, divide by scale.
  IntMat gram_scaled = Gram(c.k_basis);
  IntMat K(k, k);
  for (long i = 0; i < k; ++i)
    for (long j = 0; j < k; ++j) {
      Int q = gram_scaled(i, j) / c.scale;
      CHECK(q * c.scale == gram_scaled(i, j)) << "non-integral Gram entry";
      K.Set(i, j, q);
    }
  Int d = Det(K);
  CHECK(Rat(d) == Rat(cert->det_l())) << "det K != certificate det_l";
  std::cout << "section Gram K (actual units), det = " << d << ":\n"
            << K << "\n";
  std::cout << "section basis rows B (scaled integer ambient coordinates, "
               "<x,y> = x.y/"
            << c.scale << ", so B B^T/" << c.scale << " = K):\n"
            << c.k_basis << "\n";

  // Minimal vectors of the section lattice K itself (paper remark data):
  // enumerate y != 0 with y^T K y <= min diagonal entry, an upper bound on
  // the minimum, then count the vectors attaining the realized minimum.
  Int diag_bound = K(0, 0);
  for (long i = 1; i < k; ++i)
    if (K(i, i) < diag_bound)
      diag_bound = K(i, i);
  std::vector<IntVec> shortest = EnumerateGramVectors(K, diag_bound);
  Int min_norm = diag_bound;
  for (const IntVec &v : shortest) {
    Int norm = QuadForm(K, v);
    if (norm < min_norm)
      min_norm = norm;
  }
  long min_count = 0;
  for (const IntVec &v : shortest)
    if (QuadForm(K, v) == min_norm)
      ++min_count;
  std::cout << "K minimal norm = " << min_norm
            << ", minimal vectors = " << min_count << "\n";

  // Discriminant group of K: the nontrivial invariant factors of its Smith
  // normal form.
  IntMat snf(k, k);
  fmpz_mat_snf(snf.raw(), K.raw()); // snf = Smith normal form of K
  std::cout << "discriminant group of K:";
  for (long i = 0; i < k; ++i)
    if (snf(i, i) != Int(1))
      std::cout << " Z/" << snf(i, i);
  std::cout << "\n";

  // Pairwise squared distances of S from the printed data alone: with
  // A = adj(K), a dual point with integer coordinates y has
  // |y|^2 = y^T A y / d (the adjugate trick).
  IntMat A = Adjugate(K);
  IntMat y = ClusterWithOrigin(cluster);
  CHECK(y.Rows() == s) << "cluster rows != s - 1";
  Rat beta_realized = 0;
  RatMat dist2(s, s);
  for (long i = 0; i < s; ++i)
    for (long j = i + 1; j < s; ++j) {
      IntVec diff = y.RowVec(i);
      diff.AddScaled(y.RowVec(j), Int(-1));
      Rat d2(QuadForm(A, diff), d);
      // Independent cross-check from the ambient-coordinate S points.
      RatVec pdiff(c.k_basis.Cols());
      for (long t = 0; t < pdiff.size(); ++t)
        fmpq_sub(pdiff.at(t), c.s_points[i].at(t),
                 c.s_points[j].at(t)); // pdiff = s_i - s_j
      CHECK(Dot(pdiff, pdiff) / Rat(c.scale) == d2)
          << "dual-coordinate distance disagrees with ambient projection";
      dist2.Set(i, j, d2);
      dist2.Set(j, i, d2);
      if (d2 > beta_realized)
        beta_realized = d2;
    }
  CHECK(beta_realized == beta) << "max pairwise dist^2 != beta";
  std::cout << "cluster (integer dual coordinates, row 0 = origin):\n"
            << y << "\n";
  std::cout << "pairwise squared distances (max = beta = " << beta << "):\n"
            << dist2 << "\n";

  // delta^2 = s^2 * ((mu - beta)/4)^l / det K, recomputed and factored.
  Factored delta2 = Factored::FromInt(Int(s)).Pow(2);
  delta2 *= Factored::FromRat((c.mu - beta) / Rat(4)).Pow(cert->dim());
  delta2 /= Factored::FromInt(d);
  CHECK(delta2.ToRat() == Rat(cert->delta2()))
      << "delta^2 mismatch vs certificate";
  CHECK(delta2 == r.delta2) << "delta^2 mismatch vs RunConstruction";
  std::cout << "delta^2 = " << delta2.ToString() << " = " << cert->delta2()
            << "\n";
  std::cout << "delta   = " << delta2.ToStringSqrt() << " = "
            << std::sqrt(delta2.ToDouble()) << "\n";
  if (cert->record_relation() == "beats") {
    Factored rec = Factored::FromRat(Rat(cert->record_delta2()));
    Factored ratio2 = delta2;
    ratio2 /= rec;
    std::cout << "certificate record baseline delta = " << rec.ToStringSqrt()
              << " = " << std::sqrt(rec.ToDouble())
              << ", ratio = " << std::sqrt(ratio2.ToDouble()) << "\n";
  }
  // The certificate's baseline is point-in-time (it may be an earlier find of
  // this project); also compare against the published table.
  if (auto pub = CenterDensitySqrPrevLowerBound(cert->dim());
      pub.has_value()) {
    Factored ratio2 = delta2;
    ratio2 /= *pub;
    std::cout << "published record delta (prev_results table) = "
              << pub->ToStringSqrt() << " = " << std::sqrt(pub->ToDouble())
              << ", ratio = " << std::sqrt(ratio2.ToDouble()) << "\n";
  }

  // Integer coefficients of the section rows w.r.t. the ambient basis. For
  // P48n/P48m the ambient basis rows are the catalogue basis vectors, so
  // T is the embedding witness against the published catalogue Gram:
  // K = T * G_cat * T^T, re-verified here.
  const Ambient &amb = GetAmbient(cert->ambient());
  IntMat T = SolveIntegerCombination(*amb.basis, c.k_basis);
  std::cout << "coefficient rows w.r.t. the " << cert->ambient()
            << " basis (rows of T, section row i = sum_j T[i][j] * b_j):\n"
            << T << "\n";
  const IntMat *g_cat = nullptr;
  if (cert->ambient() == "P48n")
    g_cat = &P48nCatalogueGram();
  else if (cert->ambient() == "P48m")
    g_cat = &P48mCatalogueGram();
  if (g_cat != nullptr) {
    IntMat t_t(T.Cols(), T.Rows()), tg(T.Rows(), T.Cols()),
        check(T.Rows(), T.Rows());
    fmpz_mat_transpose(t_t.raw(), T.raw());         // t_t = T^T
    fmpz_mat_mul(tg.raw(), T.raw(), g_cat->raw());  // tg = T * G_cat
    fmpz_mat_mul(check.raw(), tg.raw(), t_t.raw()); // check = T*G_cat*T^T
    CHECK(check == K) << "T * G_cat * T^T != K";
    std::cout << "verified: T * G_catalogue * T^T = K (embedding witness "
                 "checks against the published "
              << cert->ambient() << " catalogue Gram)\n";
  }

  // Simplex presentation when S = {0} u a basis of M = K* (cluster matrix
  // unimodular): K' = C^-T K C^-1 is the section Gram in the basis dual to
  // S \ {0}, and C A C^T = d * K'^-1 is the integer dual Gram whose entries
  // give the Theorem-2 conditions.
  const IntMat &C = cluster;
  if (C.Rows() == k && (Det(C) == Int(1) || Det(C) == Int(-1))) {
    IntMat cinv = Adjugate(C);
    if (Det(C) == Int(-1))
      for (long i = 0; i < k; ++i)
        for (long j = 0; j < k; ++j)
          cinv.Set(i, j, -cinv(i, j));
    // cinv = C^-1 exactly (adjugate over det = +-1).
    IntMat cinv_t(k, k), tmp(k, k), kp(k, k);
    fmpz_mat_transpose(cinv_t.raw(), cinv.raw());   // cinv_t = C^-T
    fmpz_mat_mul(tmp.raw(), cinv_t.raw(), K.raw()); // tmp = C^-T * K
    fmpz_mat_mul(kp.raw(), tmp.raw(), cinv.raw());  // kp = C^-T * K * C^-1
    IntMat c_t(k, k), dual_scaled(k, k);
    fmpz_mat_transpose(c_t.raw(), C.raw());                // c_t = C^T
    fmpz_mat_mul(tmp.raw(), C.raw(), A.raw());             // tmp = C * adj(K)
    fmpz_mat_mul(dual_scaled.raw(), tmp.raw(), c_t.raw()); // = C*adj(K)*C^T
    CHECK(Det(kp) == d) << "simplex-basis Gram determinant changed";
    std::cout << "cluster is unimodular: S = {0} u dual basis. Simplex "
                 "presentation:\n";
    std::cout << "K' (section Gram in the basis dual to S), det = " << d
              << ":\n"
              << kp << "\n";
    std::cout << d << " * K'^-1 (dual Gram, Theorem-2 data):\n"
              << dual_scaled << "\n";
    // Reduced form 1/q * (integer matrix) with the content pulled out, the
    // presentation M = K'^-1 used in the paper.
    Int content = 0;
    for (long i = 0; i < k; ++i)
      for (long j = 0; j < k; ++j)
        fmpz_gcd(content.raw(), content.raw(),
                 dual_scaled.Entry(i, j)); // content = gcd of entries
    IntMat reduced(k, k);
    for (long i = 0; i < k; ++i)
      for (long j = 0; j < k; ++j)
        reduced.Set(i, j, dual_scaled(i, j) / content);
    std::cout << "M = K'^-1 = " << Rat(content, d) << " *\n" << reduced << "\n";
    // Theorem-2 conditions at beta: diagonal entries and pairwise
    // m_ii + m_jj - 2 m_ij, all <= beta * d.
    Rat beta_d = beta * Rat(d);
    CHECK(beta_d.get_den() == Int(1)) << "beta * det K not integral";
    Int bd = beta_d.get_num();
    Int worst = 0;
    for (long i = 0; i < k; ++i) {
      CHECK(dual_scaled(i, i) <= bd) << "Theorem-2 diagonal condition fails";
      if (dual_scaled(i, i) > worst)
        worst = dual_scaled(i, i);
      for (long j = i + 1; j < k; ++j) {
        Int m =
            dual_scaled(i, i) + dual_scaled(j, j) - Int(2) * dual_scaled(i, j);
        CHECK(m <= bd) << "Theorem-2 pairwise condition fails";
        if (m > worst)
          worst = m;
      }
    }
    CHECK(worst == bd) << "beta not attained in simplex presentation";
    std::cout << "Theorem-2 conditions hold with beta = " << bd << "/" << d
              << " = " << beta << " (attained)\n";
    // Embedding witness in the simplex basis: the basis with Gram K' is
    // C^-T applied to the section rows, so its coefficient rows are
    // T' = C^-T * T and K' = T' * G_cat * T'^T.
    IntMat tp(k, T.Cols());
    fmpz_mat_mul(tp.raw(), cinv_t.raw(), T.raw()); // tp = C^-T * T
    std::cout << "simplex-basis coefficient rows T' = C^-T * T (K' = "
                 "T' * G * T'^T):\n"
              << tp << "\n";
    if (g_cat != nullptr) {
      IntMat tp_t(tp.Cols(), tp.Rows()), tpg(tp.Rows(), tp.Cols()),
          check(tp.Rows(), tp.Rows());
      fmpz_mat_transpose(tp_t.raw(), tp.raw());         // tp_t = T'^T
      fmpz_mat_mul(tpg.raw(), tp.raw(), g_cat->raw());  // tpg = T' * G_cat
      fmpz_mat_mul(check.raw(), tpg.raw(), tp_t.raw()); // = T'*G_cat*T'^T
      CHECK(check == kp) << "T' * G_cat * T'^T != K'";
      std::cout << "verified: T' * G_catalogue * T'^T = K'\n";
    }
  }
  std::cout << "\n";
}

} // namespace
} // namespace antipode

int main(int argc, char **argv) {
  const antipode::ScopedLogging logging(argv[0]);
  if (argc < 2) {
    LOG(ERROR) << "usage: describe_cert_main <certificate.txtpb> ...";
    return 2;
  }
  for (int i = 1; i < argc; ++i)
    antipode::Describe(argv[i]);
  return 0;
}
