// Prints the paper-facing data of an antipode certificate, recomputing every
// number in exact arithmetic. The output is meant to stand on its own: a
// reader who trusts nothing but the printed matrices can re-derive every
// claim, so it carries all the inputs of Theorem 1 -- the antipode density
// formula of Conway-Sloane, Invent. Math. 123 (1996) 309-313 --
//
//   * the ambient parameters n, mu (with its provenance) and the ambient's own
//     actual Gram G, checked unimodular here -- verbatim the published
//     catalogue Gram for P48n/P48m, so the embedding data below is anchored to
//     an object the reader holds independently of this repo's frame;
//   * the actual (unscaled) section Gram K, det K, and det L computed
//     independently from a basis of L = Lambda intersect V;
//   * the k x n integer coefficient rows T of the section w.r.t. the ambient
//     basis, with K = T G T^T re-verified, plus the content of T -- the
//     saturation witness for K = Lambda intersect U;
//   * the exact pairwise squared-distance matrix of S = {0} u cluster rows
//     (via the adjugate trick, cross-checked against the ambient-coordinate S
//     points), and the factored delta^2 with the formula's inputs spelled out;
//   * when the cluster matrix is unimodular, i.e. S is {0} plus a basis of
//     M = K*, the simplex presentation: the section Gram K' in the basis dual
//     to S and the integer dual Gram det*K'^-1, with the conditions of
//     Theorem 2 of Chen et al. (arXiv:2505.02394) checked;
//   * the packing itself -- a basis and Gram of L = Lambda intersect V and the
//     coset representatives t_i, in ambient coordinates and as coordinate
//     vectors c_i over that basis, so A(S) = union_i (Z^l + c_i) can be built
//     from the printed data alone, together with the lattice points
//     w_i = t_i + u_i that realize the cluster (W G T^T = y; in the simplex
//     presentation additionally W G T'^T = the identity under the zero row,
//     i.e. S is literally {0} u the basis of M dual to the rows of T').
//
// Every printed relation is also CHECK-enforced, so a describe run that exits
// 0 is itself a verification pass (verify_main remains the primary verifier).
//
//   bazel run -c opt //sphere_packing/cli:describe_cert_main -- <cert.txtpb>
//   ...
#include "sphere_packing/base/exact.h"
#include "sphere_packing/base/published_records.h"
#include "sphere_packing/cli/logging.h"
#include "sphere_packing/core/certificate.h"
#include "sphere_packing/core/packing.h"
#include "sphere_packing/lattices/ambients.h"
#include "sphere_packing/lattices/p48nm.h"
#include "sphere_packing/linalg/lattice_ops.h"
#include "sphere_packing/linalg/linalg.h"

#include "absl/log/check.h"
#include "absl/log/log.h"

#include <cmath>
#include <iostream>
#include <string>

namespace antipode::cli {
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
  auto cert = core::ReadCertificate(path);
  CHECK(cert.has_value()) << path << ": malformed certificate";
  core::PackingSpec c = core::SpecFromCertificate(*cert);
  core::Packing r = core::BuildPacking(c);
  CHECK(r.all_match) << path << ": construction re-verification failed";

  const lattices::Ambient &amb = lattices::GetAmbient(cert->ambient());
  const long n = c.lambda_basis.Rows();
  const long k = c.k_basis.Rows();
  const long s = cert->s();
  const Rat beta(cert->beta());
  const IntMat cluster = core::MatFromProto(cert->cluster());
  std::cout << "==== " << path << " ====\n";
  // The canonical filename this certificate's own contents imply. A file whose
  // name differs from this was named by hand or by an older scheme.
  std::cout << "canonical basename: " << core::CertificateBasename(*cert)
            << " (this file: " << path << ")\n";
  std::cout << "ambient " << cert->ambient() << ": n = " << n
            << ", minimal norm mu = " << c.mu
            << (c.check_min_norm
                    ? " (re-verified here: Lambda has no shorter vector)"
                    : " (from the published construction/catalogue; the dim-48"
                      " empty-ball check is not re-run)")
            << "\n";
  std::cout << "dim l = " << cert->dim() << ", k = " << k << ", s = " << s
            << ", beta = " << beta
            << ", packing minimal squared distance mu - beta = "
            << (c.mu - beta) << " (sphere radius sqrt(mu - beta)/2)\n";
  CHECK(lattices::AmbientGramHash(*amb.basis) == cert->ambient_gram_hash())
      << "the rebuilt " << cert->ambient()
      << " is not the lattice this certificate was written against";
  std::cout << "ambient Gram hash " << cert->ambient_gram_hash()
            << " matches the freshly rebuilt " << cert->ambient() << "\n";

  // Actual section Gram K: Gram(k_basis) is in scaled units, divide by scale.
  IntMat gram_scaled = linalg::Gram(c.k_basis);
  IntMat K(k, k);
  for (long i = 0; i < k; ++i)
    for (long j = 0; j < k; ++j) {
      Int q = gram_scaled(i, j) / c.scale;
      CHECK(q * c.scale == gram_scaled(i, j)) << "non-integral Gram entry";
      K.Set(i, j, q);
    }
  Int d = linalg::Det(K);
  CHECK(Rat(d) == Rat(cert->det_l())) << "det K != certificate det_l";
  // det L comes from BuildPacking, which built an actual basis of
  // L = Lambda intersect V and took its Gram determinant -- a computation that
  // never touches K. It equals det K because Lambda is unimodular, and that
  // identity is what licenses evaluating the density formula below from det K.
  CHECK(r.det_l == Rat(d)) << "det L != det K";
  std::cout << "section Gram K (actual units), det K = " << d << ":\n"
            << K << "\n";
  std::cout << "det L = " << r.det_l
            << " (L = Lambda intersect V, from an independently computed L "
               "basis) = det K, as Lambda is unimodular\n";
  std::cout << "section basis rows B (scaled integer ambient coordinates, "
               "<x,y> = x.y/"
            << c.scale << ", so B B^T/" << c.scale << " = K):\n"
            << c.k_basis << "\n";

  // Minimal vectors of the section lattice K itself (paper remark data):
  // enumerate y != 0 with y^T K y <= min diagonal entry, an upper bound on
  // the minimum, then count the vectors attaining the realized minimum. The
  // printed count is an exhaustive count, so the enumeration must be the
  // certified exact one (the fast enumerator may silently undercount).
  Int diag_bound = K(0, 0);
  for (long i = 1; i < k; ++i)
    if (K(i, i) < diag_bound)
      diag_bound = K(i, i);
  std::vector<IntVec> shortest =
      linalg::EnumerateGramVectorsExact(K, diag_bound);
  Int min_norm = diag_bound;
  for (const IntVec &v : shortest) {
    Int norm = linalg::QuadForm(K, v);
    if (norm < min_norm)
      min_norm = norm;
  }
  long min_count = 0;
  for (const IntVec &v : shortest)
    if (linalg::QuadForm(K, v) == min_norm)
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
  IntMat A = linalg::Adjugate(K);
  IntMat y = ClusterWithOrigin(cluster);
  CHECK(y.Rows() == s) << "cluster rows != s - 1";
  Rat beta_realized = 0;
  RatMat dist2(s, s);
  for (long i = 0; i < s; ++i)
    for (long j = i + 1; j < s; ++j) {
      IntVec diff = y.RowVec(i);
      diff.AddScaled(y.RowVec(j), Int(-1));
      Rat d2(linalg::QuadForm(A, diff), d);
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
  CHECK(delta2 == r.delta2) << "delta^2 mismatch vs BuildPacking";
  std::cout << "delta^2 = s^2 * ((mu - beta)/4)^l / det L = " << s << "^2 * (("
            << c.mu << " - " << beta << ")/4)^" << cert->dim() << " / " << d
            << "\n";
  std::cout << "delta^2 = " << delta2.ToString() << " = " << cert->delta2()
            << "\n";
  std::cout << "delta   = " << delta2.ToStringSqrt() << " = "
            << std::sqrt(delta2.ToDouble()) << "\n";
  if (cert->delta2_record_relation() == "beats") {
    Factored delta2_rec = Factored::FromRat(Rat(cert->delta2_record()));
    Factored ratio2 = delta2;
    ratio2 /= delta2_rec;
    std::cout << "certificate delta^2 record baseline delta = "
              << delta2_rec.ToStringSqrt() << " = "
              << std::sqrt(delta2_rec.ToDouble())
              << ", ratio = " << std::sqrt(ratio2.ToDouble()) << "\n";
  }
  // The certificate's baseline is point-in-time (it may be an earlier find of
  // this project); also compare against the published table.
  if (auto pub_delta2 = base::RecordDelta2(cert->dim());
      pub_delta2.has_value()) {
    Factored ratio2 = delta2;
    ratio2 /= *pub_delta2;
    std::cout << "published delta^2 record delta (published_records table) = "
              << pub_delta2->ToStringSqrt() << " = "
              << std::sqrt(pub_delta2->ToDouble())
              << ", ratio = " << std::sqrt(ratio2.ToDouble()) << "\n";
  }

  // The kissing claim, when present (recount it with verify_main
  // --kissing; the claim's baseline is point-in-time like the density
  // one, so today's table is shown beside it).
  if (!cert->kissing_record_relation().empty()) {
    std::cout << "kissing = " << cert->kissing() << " ("
              << cert->kissing_record_relation()
              << " the certificate's kissing record baseline "
              << cert->kissing_record() << ")\n";
    if (auto pub_kissing = base::RecordKissing(cert->dim());
        pub_kissing.has_value())
      std::cout << "published kissing record (published_records table) = "
                << *pub_kissing << "\n";
  }

  // The ambient lattice itself. The section data above is only as strong as
  // the Lambda it is written against, so print Lambda's own actual Gram
  // G = Gram(lambda_basis)/scale. For P48n/P48m this matrix is verbatim the
  // published catalogue Gram (BuildP48n/m re-verify Gram(basis) == scale *
  // G_catalogue on every build), so the embedding data below can be checked
  // against the catalogue without this repo's frame; for P48p/P48q it is the
  // repo's ternary-code frame (generator conventions in lattices/p48pq.cc).
  IntMat gram_amb_scaled = linalg::Gram(c.lambda_basis);
  IntMat G(n, n);
  for (long i = 0; i < n; ++i)
    for (long j = 0; j < n; ++j) {
      Int q = gram_amb_scaled(i, j) / c.scale;
      CHECK(q * c.scale == gram_amb_scaled(i, j))
          << "non-integral ambient Gram entry";
      G.Set(i, j, q);
    }
  CHECK(linalg::Det(G) == Int(1)) << "ambient Lambda is not unimodular";
  bool even = true;
  for (long i = 0; i < n; ++i)
    even = even && (G(i, i) % Int(2) == Int(0));
  const IntMat *g_cat = nullptr;
  const char *cat_entry = nullptr;
  if (cert->ambient() == "P48n") {
    g_cat = &lattices::P48nCatalogueGram();
    cat_entry = "CQ48a";
  } else if (cert->ambient() == "P48m") {
    g_cat = &lattices::P48mCatalogueGram();
    cat_entry = "P48m";
  }
  std::cout << "ambient Gram G (actual units), det Lambda = 1, "
            << (even ? "even" : "odd") << ", minimal norm mu = " << c.mu
            << ":\n"
            << G << "\n";
  if (g_cat != nullptr) {
    CHECK(G == *g_cat) << "ambient Gram != published catalogue Gram";
    std::cout << "G is verbatim the Nebe-Sloane catalogue Gram of "
              << cert->ambient() << " (entry " << cat_entry << ")\n";
  }

  // Integer coefficients of the section rows w.r.t. that basis: the embedding
  // witness K = T * G * T^T, frame-independent (against the catalogue Gram
  // itself for P48n/P48m), re-verified here.
  IntMat T = linalg::CoordinatesInBasis(*amb.basis, c.k_basis);
  std::cout << "coefficient rows w.r.t. the " << cert->ambient()
            << " basis (rows of T, section row i = sum_j T[i][j] * b_j):\n"
            << T << "\n";
  IntMat t_t(T.Cols(), T.Rows()), tg(T.Rows(), T.Cols()),
      tgt(T.Rows(), T.Rows());
  fmpz_mat_transpose(t_t.raw(), T.raw());       // t_t = T^T
  fmpz_mat_mul(tg.raw(), T.raw(), G.raw());     // tg = T * G
  fmpz_mat_mul(tgt.raw(), tg.raw(), t_t.raw()); // tgt = T * G * T^T
  CHECK(tgt == K) << "T * G * T^T != K";
  std::cout << "verified: T * G * T^T = K\n";

  // Saturation witness. K = Lambda intersect U -- rather than a finite-index
  // sublattice of it, which would invalidate Theorem 1 -- exactly when the row
  // lattice of T is saturated in Z^n, i.e. the content of T (the gcd of its
  // k x k minors, computed as the covolume of T's columns in Z^k) is 1.
  // BuildPacking CHECK-enforces this internally; printing the number makes
  // it checkable from the printed T alone.
  const Int content = linalg::Det(linalg::HermiteBasis(t_t));
  CHECK(content == Int(1)) << "T is not saturated: K != Lambda intersect U";
  std::cout << "content of T (gcd of its " << k << " x " << k
            << " minors) = " << content
            << ", so the rows of T are saturated in Z^" << n
            << ": K = Lambda intersect U\n";

  // Simplex presentation when S = {0} u a basis of M = K* (cluster matrix
  // unimodular): K' = C^-T K C^-1 is the section Gram in the basis dual to
  // S \ {0}, and C A C^T = d * K'^-1 is the integer dual Gram whose entries
  // give the Theorem-2 conditions. T' outlives the block: the W section at
  // the end restates the cluster against it.
  IntMat simplex_tp;
  const IntMat &C = cluster;
  if (C.Rows() == k &&
      (linalg::Det(C) == Int(1) || linalg::Det(C) == Int(-1))) {
    IntMat cinv = linalg::Adjugate(C);
    if (linalg::Det(C) == Int(-1))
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
    CHECK(linalg::Det(kp) == d) << "simplex-basis Gram determinant changed";
    std::cout << "cluster is unimodular: S = {0} u dual basis. Simplex "
                 "presentation:\n";
    std::cout << "K' (section Gram in the basis dual to S), det = " << d
              << ":\n"
              << kp << "\n";
    std::cout << d
              << " * K'^-1 (dual Gram, the data of Theorem 2 of Chen et al., "
                 "arXiv:2505.02394):\n"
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
    std::cout << "the conditions of Theorem 2 (Chen et al., arXiv:2505.02394) "
                 "hold with beta = "
              << bd << "/" << d << " = " << beta << " (attained)\n";
    // Embedding witness in the simplex basis: the basis with Gram K' is
    // C^-T applied to the section rows, so its coefficient rows are
    // T' = C^-T * T and K' = T' * G * T'^T.
    IntMat tp(k, T.Cols());
    fmpz_mat_mul(tp.raw(), cinv_t.raw(), T.raw()); // tp = C^-T * T
    std::cout << "simplex-basis coefficient rows T' = C^-T * T (K' = "
                 "T' * G * T'^T):\n"
              << tp << "\n";
    simplex_tp = tp;
    IntMat tp_t(tp.Cols(), tp.Rows()), tpg(tp.Rows(), tp.Cols()),
        tpgt(tp.Rows(), tp.Rows());
    fmpz_mat_transpose(tp_t.raw(), tp.raw());        // tp_t = T'^T
    fmpz_mat_mul(tpg.raw(), tp.raw(), G.raw());      // tpg = T' * G
    fmpz_mat_mul(tpgt.raw(), tpg.raw(), tp_t.raw()); // tpgt = T' * G * T'^T
    CHECK(tpgt == kp) << "T' * G * T'^T != K'";
    std::cout << "verified: T' * G * T'^T = K'\n";
  }

  // The packing itself: A(S) = union_i (t_i + L) inside V. BuildPacking
  // produced an LLL-reduced basis B_L of L = Lambda intersect V and, for each
  // u_i, a coset representative t_i = pi_V(w_i) with w_i in Lambda and
  // pi_U(w_i) = u_i (t_0 = 0) -- the constructive proof that S lies in
  // pi_U(Lambda), and the data needed to build the packing rather than only
  // certify its density.
  const IntMat &bl = r.l_basis;
  const long l = bl.Rows();
  CHECK(l == cert->dim()) << "L rank != certificate dim";
  IntMat gram_l_scaled = linalg::Gram(bl);
  IntMat GL(l, l);
  for (long i = 0; i < l; ++i)
    for (long j = 0; j < l; ++j) {
      Int q = gram_l_scaled(i, j) / c.scale;
      CHECK(q * c.scale == gram_l_scaled(i, j)) << "non-integral L Gram entry";
      GL.Set(i, j, q);
    }
  CHECK(Rat(linalg::Det(GL)) == r.det_l)
      << "det of the printed L Gram != det L";
  std::cout << "L basis rows B_L (scaled integer ambient coordinates, LLL "
               "reduced, so B_L B_L^T/"
            << c.scale << " = G_L):\n"
            << bl << "\n";
  std::cout << "L Gram G_L (actual units), det = " << linalg::Det(GL) << ":\n"
            << GL << "\n";

  // Coordinates of each t_i in the basis B_L: t_i lies in V = span_Q(L), so
  // c_i B_L = t_i is solvable over Q, by c_i = (t_i B_L^T)(B_L B_L^T)^{-1}
  // (the scale cancels between the two factors). Each solve is verified by
  // multiplying back, which is also the check that t_i really lies in V.
  RatMat gl_inv = linalg::RationalInverse(gram_l_scaled);
  RatMat tmat(s, n), cmat(s, l);
  IntMat wmat(s, n); // w_i = t_i + u_i, a lattice vector of Lambda
  for (long i = 0; i < s; ++i) {
    const RatVec &t = r.translates[i];
    RatVec v(l); // v_j = <t_i, B_L row j> in scaled units
    for (long j = 0; j < l; ++j)
      v.Set(j, Dot(t, ToRatVec(bl.RowVec(j))));
    RatVec back(n), tred(n);
    for (long m = 0; m < l; ++m) {
      Rat acc;
      for (long j = 0; j < l; ++j)
        acc += v[j] * gl_inv(j, m); // acc = (v * (B_L B_L^T)^{-1})_m
      back.AddScaled(ToRatVec(bl.RowVec(m)), acc); // back += c_m * B_L row m
      // Reduce the representative into the fundamental cell of B_L: dropping
      // floor(c_m) subtracts a point of L, leaving the coset t_i + L -- and so
      // the packing -- unchanged, but keeping the printed numbers small (the
      // raw representatives come from a lattice solve and can be enormous).
      const Int num = acc.get_num(), den = acc.get_den();
      Int fl;
      fmpz_fdiv_q(fl.raw(), num.raw(), den.raw()); // fl = floor(acc)
      const Rat red = acc - Rat(fl);
      cmat.Set(i, m, red);
      tred.AddScaled(ToRatVec(bl.RowVec(m)), red); // tred += red * B_L row m
    }
    CHECK(back == t) << "t_" << i << " is not in the Q-span of L";
    for (long d2 = 0; d2 < n; ++d2) {
      tmat.Set(i, d2, tred[d2]);
      // w_i = t_i + u_i is a vector of Lambda, hence integral in scaled
      // coordinates: t_i differs from pi_V(w) by a point of L, and u_i in U.
      const Rat w = tred[d2] + c.s_points[i][d2];
      CHECK(w.get_den() == Int(1))
          << "t_" << i << " + u_" << i << " is not integral";
      wmat.Set(i, d2, w.get_num());
    }
  }
  // Each translate is realized by an actual lattice point: the solve below
  // CHECK-fails unless every w_i lies in Lambda, and its ambient-basis
  // coefficient rows W close the loop with the cluster -- W G T^T recovers the
  // dual coordinates y, since <w_i, k_j> = <u_i, k_j>. That identity restates
  // the whole certificate in the ambient's published frame.
  IntMat W = linalg::CoordinatesInBasis(c.lambda_basis, wmat);
  IntMat wg(s, n), wgt(s, k);
  fmpz_mat_mul(wg.raw(), W.raw(), G.raw());     // wg = W * G
  fmpz_mat_mul(wgt.raw(), wg.raw(), t_t.raw()); // wgt = W * G * T^T
  CHECK(wgt == y) << "W * G * T^T != the cluster dual coordinates";
  // Distinct cosets: if t_i - t_j were in L the two translates would coincide
  // and the packing would carry fewer than s of them, so no difference of
  // coordinate vectors may be integral.
  for (long i = 0; i < s; ++i)
    for (long j = i + 1; j < s; ++j) {
      bool integral = true;
      for (long m = 0; m < l && integral; ++m)
        integral = (cmat(i, m) - cmat(j, m)).get_den() == Int(1);
      CHECK(!integral) << "translates " << i << " and " << j
                       << " are the same coset of L";
    }
  std::cout << "translates t_i (scaled ambient coordinates, t_0 = 0, reduced "
               "into the fundamental cell of B_L; A(S) = union_i (t_i + L)):\n"
            << tmat << "\n";
  std::cout << "translate coordinates c_i in the basis B_L (t_i = c_i B_L), so "
               "intrinsically A(S) = union_i (Z^"
            << l << " + c_i) under the form G_L:\n"
            << cmat << "\n";
  std::cout << "the " << s
            << " cosets are pairwise distinct (no c_i - c_j is integral); "
               "every pair of centers is at squared distance >= mu - beta = "
            << r.min_dist2
            << " by Theorem 1 (Conway-Sloane, Invent. Math. 123 (1996) "
               "309-313)\n";
  std::cout << "lattice points w_i = t_i + u_i as coefficient rows W w.r.t. "
               "the "
            << cert->ambient() << " basis (w_i in Lambda, pi_U(w_i) = u_i):\n"
            << W << "\n";
  std::cout << "verified: W * G * T^T = the cluster matrix above, i.e. every "
               "u_i is the U-projection of a lattice point\n";
  // Against the simplex basis the same witnesses read with no cluster matrix
  // at all: W G T'^T = [y C^-1] = the identity under the zero row, so the
  // printed (G, T', W) alone certify S = {0} u the dual basis of T''s rows.
  if (simplex_tp.Rows() > 0) {
    IntMat stp_t(simplex_tp.Cols(), simplex_tp.Rows());
    fmpz_mat_transpose(stp_t.raw(), simplex_tp.raw()); // stp_t = T'^T
    IntMat wgtp(s, k);
    fmpz_mat_mul(wgtp.raw(), wg.raw(), stp_t.raw()); // wgtp = W * G * T'^T
    IntMat expected(s, k);
    for (long i = 0; i < k; ++i)
      expected.Set(i + 1, i, Int(1));
    CHECK(wgtp == expected) << "W * G * T'^T != [0; I]";
    std::cout << "verified: W * G * T'^T = [0; I_" << k
              << "] (zero row, then the identity): against the simplex basis "
                 "T', S = {0} u the dual basis, so (G, T', W) alone specify "
                 "the packing\n";
  }
  std::cout << "\n";
}

} // namespace
} // namespace antipode::cli

int main(int argc, char **argv) {
  const antipode::cli::ScopedLogging logging(argv[0]);
  if (argc < 2) {
    LOG(ERROR) << "usage: describe_cert_main <certificate.txtpb> ...";
    return 2;
  }
  for (int i = 1; i < argc; ++i)
    antipode::cli::Describe(argv[i]);
  return 0;
}
