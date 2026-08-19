// SimplexScore tests: exact expected optima on the paper's P48 section Grams
// (pure-Gram, no lattice build -- milliseconds), the lower-bound sandwich
// against the general engine, and the must-not-abort junk-magnitude path.
#include "sphere_packing/search/simplex_score.h"

#include "sphere_packing/base/exact.h"
#include "sphere_packing/core/chlww25_sections.h"
#include "sphere_packing/core/leech_packings.h"
#include "sphere_packing/linalg/linalg.h"
#include "sphere_packing/search/cluster_engine.h"

#include "gtest/gtest.h"

#include <random>

namespace antipode::search {
namespace {

// Every reported cluster must be a genuine antipode certificate for its own
// score: s-1 distinct nonzero dual points whose norms and pairwise squared
// distances (in the exact d-scaled dual form A = Adjugate(kg)) max out at
// exactly beta * d, with beta < mu, and delta2 in the engine's exact form.
void ExpectValidCluster(const IntMat &kg, const Rat &mu, int l,
                        const SimplexResult &r) {
  const Int d = linalg::Det(kg);
  const IntMat A = linalg::Adjugate(kg);
  ASSERT_EQ(r.cluster.Rows(), r.s - 1);
  if (r.s == 1) {
    EXPECT_EQ(r.beta, Rat(0));
    EXPECT_EQ(r.delta2, RPow(mu / 4, l) / Rat(d));
    return;
  }
  Int bmax = 0;
  for (long i = 0; i < r.cluster.Rows(); ++i) {
    const IntVec y = r.cluster.RowVec(i);
    EXPECT_FALSE(y.IsZero());
    const Int norm = linalg::QuadForm(A, y);
    if (norm > bmax)
      bmax = norm;
    for (long j = i + 1; j < r.cluster.Rows(); ++j) {
      IntVec diff(y.size());
      _fmpz_vec_sub(diff.data(), y.data(), r.cluster.RowPtr(j), y.size());
      EXPECT_FALSE(diff.IsZero()); // points are distinct
      const Int dist = linalg::QuadForm(A, diff);
      if (dist > bmax)
        bmax = dist;
    }
  }
  EXPECT_EQ(Rat(bmax, d), r.beta);
  EXPECT_LT(r.beta, mu);
  EXPECT_EQ(r.delta2,
            Rat(r.s) * Rat(r.s) * RPow((mu - r.beta) / 4, l) / Rat(d));
}

// Dimension 45 (P48p k=3, paper): the dual basis itself is the optimal
// simplex -- beta = 1/4, s = 4, zero greedy moves needed.
TEST(SimplexScore, Dim45Simplex) {
  const IntMat kg = {{6, -2, -2}, {-2, 6, -2}, {-2, -2, 6}};
  ASSERT_EQ(linalg::Det(kg), Int(128));
  const SimplexResult r = SimplexScore(kg, Rat(6), 45);
  EXPECT_EQ(r.s, 4);
  EXPECT_EQ(r.beta, Rat(1, 4));
  EXPECT_EQ(r.delta2, Rat(16) * RPow(Rat(23, 16), 45) / Rat(128));
  ExpectValidCluster(kg, Rat(6), 45, r);
}

// Dimension 44 (P48p k=4, paper): beta = 16/55, s = 5.
TEST(SimplexScore, Dim44Simplex) {
  const IntMat kg = {
      {6, -2, -1, -1}, {-2, 6, -2, -1}, {-1, -2, 6, -2}, {-1, -1, -2, 6}};
  ASSERT_EQ(linalg::Det(kg), Int(605));
  const SimplexResult r = SimplexScore(kg, Rat(6), 44);
  EXPECT_EQ(r.s, 5);
  EXPECT_EQ(r.beta, Rat(16, 55));
  EXPECT_EQ(r.delta2, Rat(25) * RPow(Rat(157, 110), 44) / Rat(605));
  ExpectValidCluster(kg, Rat(6), 44, r);
}

// Dimension 43 (P48p k=5, the certified record P48p-sa-dim43-1): the raw
// adjugate is a strict local minimum of the single-move neighborhood
// (b = 1876, beta = 67/140); the optimum b = 1141 (beta = 163/560) needs one
// composite depth-2 move. THE regression test for the depth-2 greedy.
TEST(SimplexScore, Dim43NeedsCompositeMove) {
  const IntMat kg = {{6, -1, -1, -2, 1},
                     {-1, 6, -1, -2, 1},
                     {-1, -1, 6, -2, 1},
                     {-2, -2, -2, 8, -4},
                     {1, 1, 1, -4, 6}};
  ASSERT_EQ(linalg::Det(kg), Int(3920));
  const SimplexResult r = SimplexScore(kg, Rat(6), 43);
  EXPECT_EQ(r.s, 6);
  EXPECT_EQ(r.beta, Rat(163, 560));
  EXPECT_EQ(r.delta2, Rat(36) * RPow(Rat(3197, 2240), 43) / Rat(3920));
  // The full prefix won, so the cluster is a complete unimodular dual basis.
  EXPECT_EQ(abs(linalg::Det(r.cluster)), Int(1));
  ExpectValidCluster(kg, Rat(6), 43, r);
}

// k = 1 (collinear): the generic path degenerates gracefully -- the single
// dual point gives s = 2, beta = 1/d, and the k=1 optimum is always the
// simplex, so the scorer matches the engine exactly.
TEST(SimplexScore, K1MatchesEngine) {
  const IntMat kg = {{6}};
  const SimplexResult r = SimplexScore(kg, Rat(6), 47);
  EXPECT_EQ(r.s, 2);
  EXPECT_EQ(r.beta, Rat(1, 6));
  const ClusterResult engine = MaximizeCluster(kg, Rat(6), 47);
  EXPECT_EQ(r.delta2, engine.delta2);
  ExpectValidCluster(kg, Rat(6), 47, r);
}

// A20 = 5I - J (Leech k=4): the regular 4-simplex (s = 5, beta = 2/5) is the
// true optimum (pinned by the engine tests), and the scorer reaches it.
TEST(SimplexScore, A20MatchesEngine) {
  const IntMat kg = {
      {4, -1, -1, -1}, {-1, 4, -1, -1}, {-1, -1, 4, -1}, {-1, -1, -1, 4}};
  const SimplexResult r = SimplexScore(kg, Rat(4), 20);
  EXPECT_EQ(r.s, 5);
  EXPECT_EQ(r.beta, Rat(2, 5));
  const ClusterResult engine = MaximizeCluster(kg, Rat(4), 20);
  EXPECT_EQ(r.delta2, engine.delta2);
  ExpectValidCluster(kg, Rat(4), 20, r);
}

// When even the best prefix scores below the s = 1 base packing, the
// baseline must win: kg = [4] at mu = 4, l = 23 has s=2 score
// (15/16)^23 < 1/4.
TEST(SimplexScore, PrefixFallbackPicksBaseline) {
  const IntMat kg = {{4}};
  const SimplexResult r = SimplexScore(kg, Rat(4), 23);
  EXPECT_EQ(r.s, 1);
  EXPECT_EQ(r.beta, Rat(0));
  EXPECT_EQ(r.delta2, Rat(1, 4));
  EXPECT_EQ(r.cluster.Rows(), 0);
}

// On the published Leech sections the scorer must sandwich between the s = 1
// baseline and the general engine's maximum (some Leech optima are not
// simplices, so only <= holds against the engine).
TEST(SimplexScore, LowerBoundOnLeechSections) {
  std::vector<core::PackingSpec> cs = core::MakeChlww25LeechSections();
  cs.push_back(core::MakeV20());
  cs.push_back(core::MakeV22());
  for (const core::PackingSpec &c : cs) {
    const IntMat kg = linalg::ActualGram(c.k_basis, c.scale);
    const int l = static_cast<int>(c.lambda_basis.Rows() - kg.Rows());
    const SimplexResult r = SimplexScore(kg, c.mu, l);
    ExpectValidCluster(kg, c.mu, l, r);
    // beta_cap = mu: the engine's default cap mu/2 could sit below a simplex
    // beta, which would break the invariant's direction.
    ClusterOptions copts;
    copts.beta_cap = c.mu;
    const ClusterResult engine = MaximizeCluster(kg, c.mu, l, copts);
    EXPECT_LE(r.delta2, engine.delta2) << c.name;
    EXPECT_GE(r.delta2, RPow(c.mu / 4, l) / Rat(linalg::Det(kg))) << c.name;
  }
}

// Random small sections: the sandwich invariant plus cluster validity on
// Grams with no special structure. The determinant is capped so the
// exhaustive engine oracle (beta_cap = mu, no truncation guards) stays fast:
// its dual enumeration grows like sqrt(det) and its clique graphs explode on
// junk sections.
TEST(SimplexScore, RandomGramsInvariant) {
  std::mt19937 rng(20260716);
  std::uniform_int_distribution<int> entry(-2, 2);
  const Rat mu(2);
  const int l = 20;
  for (int trial = 0; trial < 40; ++trial) {
    const long k = 3 + trial % 2;
    IntMat b(k, k);
    do {
      for (long i = 0; i < k; ++i)
        for (long j = 0; j < k; ++j)
          b.Set(i, j, entry(rng));
    } while (linalg::Det(b) == Int(0) || abs(linalg::Det(b)) > Int(5));
    const IntMat kg = linalg::Gram(b);
    const SimplexResult r = SimplexScore(kg, mu, l);
    ExpectValidCluster(kg, mu, l, r);
    ClusterOptions copts;
    copts.beta_cap = mu;
    const ClusterResult engine = MaximizeCluster(kg, mu, l, copts);
    EXPECT_LE(r.delta2, engine.delta2) << "trial " << trial;
    EXPECT_GE(r.delta2, RPow(mu / 4, l) / Rat(linalg::Det(kg)))
        << "trial " << trial;
  }
}

// Junk-magnitude sections must degrade, never abort: scaling the dim-45 Gram
// by 10^30 pushes the adjugate past ReduceGramWithTransform's float-proxy
// CHECKs, so the reduced seed must be skipped (not CHECK-fail the process).
// The greedy itself is scale-invariant, so the result is exactly the scaled
// dim-45 optimum.
TEST(SimplexScore, JunkMagnitudeDoesNotAbort) {
  const IntMat kg = {{6, -2, -2}, {-2, 6, -2}, {-2, -2, 6}};
  const Int c = IPow(Int(10), 30);
  IntMat kc(3, 3);
  for (long i = 0; i < 3; ++i)
    for (long j = 0; j < 3; ++j)
      kc.Set(i, j, kg(i, j) * c);
  const SimplexResult r = SimplexScore(kc, Rat(6), 45);
  EXPECT_FALSE(r.used_reduced_seed);
  EXPECT_EQ(r.s, 4);
  EXPECT_EQ(r.beta, Rat(1, 4) / Rat(c));
  EXPECT_EQ(r.delta2, Rat(16) * RPow((Rat(6) - r.beta) / 4, 45) /
                          Rat(IPow(Int(10), 90) * Int(128)));
  ExpectValidCluster(kc, Rat(6), 45, r);
}

// The scorer is RNG-free with fixed scan orders and exact tie-breaks: two
// calls must agree bit for bit.
TEST(SimplexScore, Deterministic) {
  const IntMat kg = {{6, -1, -1, -2, 1},
                     {-1, 6, -1, -2, 1},
                     {-1, -1, 6, -2, 1},
                     {-2, -2, -2, 8, -4},
                     {1, 1, 1, -4, 6}};
  const SimplexResult a = SimplexScore(kg, Rat(6), 43);
  const SimplexResult b = SimplexScore(kg, Rat(6), 43);
  EXPECT_EQ(a.delta2, b.delta2);
  EXPECT_EQ(a.s, b.s);
  EXPECT_EQ(a.beta, b.beta);
  EXPECT_EQ(a.cluster, b.cluster);
}

} // namespace
} // namespace antipode::search
