#include "sphere_packing/search/cluster_engine.h"

#include "sphere_packing/base/exact.h"
#include "sphere_packing/core/chlww25_sections.h"
#include "sphere_packing/core/cs96_sections.h"
#include "sphere_packing/core/leech_packings.h"
#include "sphere_packing/core/packing.h"
#include "sphere_packing/lattices/p48pq.h"
#include "sphere_packing/lattices/ternary_codes.h"
#include "sphere_packing/linalg/lattice_ops.h"
#include "sphere_packing/linalg/linalg.h"

#include "gtest/gtest.h"

#include <random>
#include <vector>

namespace antipode::search {
namespace {

using search::ClusterResult;
using search::MaximizeCluster;

ClusterResult RunEngine(const core::PackingSpec &c) {
  const int k = static_cast<int>(c.k_basis.Rows());
  const int l = static_cast<int>(c.lambda_basis.Rows()) - k;
  IntMat kg = linalg::ActualGram(c.k_basis, c.scale);
  return MaximizeCluster(kg, c.mu, l);
}

// The engine must find a cluster at least as dense as the published packing
// (its delta^2, not published_records).
void ExpectDominatesPublishedDelta2(const core::PackingSpec &c) {
  ClusterResult r = RunEngine(c);
  EXPECT_GE(r.delta2, c.expected_delta2.ToRat())
      << c.name << ": engine delta^2 " << r.delta2.get_str()
      << " below published " << c.expected_delta2.ToRat().get_str();
}

// Build P48p once (expensive) and reuse across the P48 section checks.
const lattices::P48Lattice &P48p() {
  static const lattices::P48Lattice p48p(
      lattices::BuildP48(lattices::PlessSymmetryCode(), "P48p"));
  return p48p;
}

// ---- Leech sections (fast) ----

TEST(ClusterEngine, DominatesV20) {
  ExpectDominatesPublishedDelta2(core::MakeV20());
}
TEST(ClusterEngine, DominatesV22) {
  ExpectDominatesPublishedDelta2(core::MakeV22());
}

TEST(ClusterEngine, DominatesLeechDelta2Records) {
  for (const core::PackingSpec &c : core::MakeChlww25LeechSections())
    ExpectDominatesPublishedDelta2(c);
}

// A20 = 5I - J: the engine must recover the regular 4-simplex (s=5, beta=2/5).
TEST(ClusterEngine, A20RegularSimplex) {
  for (const core::PackingSpec &c : core::MakeChlww25LeechSections()) {
    if (c.name != "A20")
      continue;
    ClusterResult r = RunEngine(c);
    EXPECT_EQ(r.s, 5);
    EXPECT_EQ(r.beta, Rat(2, 5));
    EXPECT_GE(r.delta2, c.expected_delta2.ToRat());
  }
}

// A23 = [6]: collinear k=1, optimum s=2, beta=1/6.
TEST(ClusterEngine, A23Collinear) {
  for (const core::PackingSpec &c : core::MakeChlww25LeechSections()) {
    if (c.name != "A23")
      continue;
    ClusterResult r = RunEngine(c);
    EXPECT_EQ(r.s, 2);
    EXPECT_EQ(r.beta, Rat(1, 6));
  }
}

TEST(ClusterEngine, CertifiedOptimumMatchesAllSubsets) {
  // K*=Z^2/sqrt(2), beta<=1: all eligible points are in {-1,0,1}^2.
  // Independently score every subset containing the origin (256 subsets).
  const IntMat g = {{2, 0}, {0, 2}};
  std::vector<IntVec> points;
  for (long a = -1; a <= 1; ++a)
    for (long b = -1; b <= 1; ++b)
      if (a || b)
        points.push_back(IntVec{a, b});
  Rat optimum;
  for (unsigned mask = 0; mask < (1u << points.size()); ++mask) {
    std::vector<IntVec> cluster{IntVec{0, 0}};
    for (size_t i = 0; i < points.size(); ++i)
      if (mask & (1u << i))
        cluster.push_back(points[i]);
    Int diameter(0);
    for (const IntVec &a : cluster)
      for (const IntVec &b : cluster) {
        const Int dx = a[0] - b[0], dy = a[1] - b[1];
        const Int d = dx * dx + dy * dy;
        if (d > diameter)
          diameter = d;
      }
    if (diameter > 2)
      continue;
    const Rat beta(diameter, Int(2));
    const Rat s(static_cast<long>(cluster.size()));
    const Rat score = s * s * RPow((Rat(2) - beta) / 4, 2) / 4;
    if (score > optimum)
      optimum = score;
  }
  ClusterOptions opts;
  opts.beta_cap = Rat(1);
  opts.exact_enumeration = true;
  auto result = MaximizeCluster(g, Rat(2), 2, opts);
  EXPECT_TRUE(result.certified);
  EXPECT_EQ(result.delta2, optimum);
  opts.max_points = 1;
  result = MaximizeCluster(g, Rat(2), 2, opts);
  EXPECT_TRUE(result.truncated);
  EXPECT_FALSE(result.certified);
  EXPECT_LE(result.delta2, optimum);
  opts.max_points = 0;
  opts.max_clique_nodes = 1;
  result = MaximizeCluster(g, Rat(2), 2, opts);
  EXPECT_TRUE(result.truncated);
  EXPECT_FALSE(result.certified);
  opts.max_clique_nodes = 0;
  opts.score_floor = optimum * 100;
  EXPECT_FALSE(MaximizeCluster(g, Rat(2), 2, opts).certified);
  opts.score_floor.reset();
  opts.exact_enumeration = false;
  EXPECT_FALSE(MaximizeCluster(g, Rat(2), 2, opts).certified);
}

// M6: the engine runs an int64 fast path when checked magnitude bounds admit
// it and the exact fmpz pipeline otherwise. Scaling K by c leaves the dual
// point set (integer coordinates) unchanged while scaling every realized beta
// by 1/c; scaling mu (and hence the default beta_cap) along keeps the same
// optimizer with delta^2 scaled by c^-(l+k). With c = 2^40 the adjugate
// magnitudes overflow int64 (k=4: entries ~ 2^120), so this pins the exact
// fallback's answer, on the same instance, to the fast path's -- s equal,
// beta and delta^2 exactly equivariant.
TEST(ClusterEngine, ExactFallbackMatchesInt64PathUnderScaling) {
  const IntMat k0 = {{5, -1, -1, -1},
                     {-1, 5, -1, -1},
                     {-1, -1, 5, -1},
                     {-1, -1, -1, 5}}; // 5I - J
  const long k = 4;
  const int l = 20;
  const ClusterResult r0 = MaximizeCluster(k0, Rat(4), l);
  EXPECT_GT(r0.s, 1); // a nontrivial cluster, so the pin below has teeth

  const Int c = IPow(Int(2), 40);
  IntMat kc(k, k);
  for (long i = 0; i < k; ++i)
    for (long j = 0; j < k; ++j)
      kc.Set(i, j, k0(i, j) * c);
  const ClusterResult rc = MaximizeCluster(kc, Rat(4) / Rat(c), l);
  EXPECT_EQ(rc.s, r0.s);
  EXPECT_EQ(rc.beta, r0.beta / Rat(c));
  EXPECT_EQ(rc.delta2, r0.delta2 / RPow(Rat(c), l + k));
  EXPECT_EQ(rc.cluster, r0.cluster); // same dual coordinates either way
}

// ---- P48 sections (slow: builds P48p) ----

TEST(ClusterEngine, DominatesCsP48Sections) {
  for (const core::PackingSpec &c : core::MakeCs96P48Sections(P48p()))
    ExpectDominatesPublishedDelta2(c);
}

TEST(ClusterEngine, DominatesNewP48Delta2Records) {
  for (const core::PackingSpec &c : core::MakeChlww25P48Sections(P48p()))
    ExpectDominatesPublishedDelta2(c);
}

// A47 = [8] in P48p: collinear k=1, optimum s=2, beta=1/8.
TEST(ClusterEngine, A47Collinear) {
  for (const core::PackingSpec &c : core::MakeChlww25P48Sections(P48p())) {
    if (c.name != "A47")
      continue;
    ClusterResult r = RunEngine(c);
    EXPECT_EQ(r.s, 2);
    EXPECT_EQ(r.beta, Rat(1, 8));
  }
}

// ---- score_floor: a speedup that must never change a >= floor verdict ----

// On every 2x2 cell of a small grid, running with score_floor = f must return
// exactly the unfloored delta^2 whenever that is >= f (ties included), and
// never claim more than it.
TEST(ClusterEngine, ScoreFloorPreservesVerdicts) {
  const Rat mu(4);
  const int l = 22;
  for (long a = 4; a <= 8; a += 2)
    for (long c = a; c <= 12; c += 2)
      for (long b = 0; 2 * b <= a; ++b) {
        IntMat kg(2, 2);
        kg.Set(0, 0, a);
        kg.Set(0, 1, b);
        kg.Set(1, 0, b);
        kg.Set(1, 1, c);
        search::ClusterOptions plain;
        plain.beta_cap = mu;
        const ClusterResult truth = MaximizeCluster(kg, mu, l, plain);

        // A floor at the true optimum: the exact value must survive (tie case).
        search::ClusterOptions at;
        at.beta_cap = mu;
        at.score_floor = truth.delta2;
        const ClusterResult r_at = MaximizeCluster(kg, mu, l, at);
        EXPECT_EQ(r_at.delta2, truth.delta2)
            << "cell (" << a << "," << b << "," << c << ")";

        // A floor above it: the engine may stop early, but must never
        // overclaim.
        search::ClusterOptions above;
        above.beta_cap = mu;
        above.score_floor = truth.delta2 * Rat(2);
        const ClusterResult r_above = MaximizeCluster(kg, mu, l, above);
        EXPECT_LE(r_above.delta2, truth.delta2)
            << "cell (" << a << "," << b << "," << c << ")";
      }
}

// ---- Gram-vector enumerator cross-check vs brute force ----

TEST(ClusterEngine, GramEnumMatchesBruteForce) {
  std::mt19937 rng(20260709);
  std::uniform_int_distribution<int> diag(6, 8);
  std::uniform_int_distribution<int> off(-1, 1);
  for (int trial = 0; trial < 40; ++trial) {
    const int k = 1 + trial % 4;
    // Random diagonally-dominant symmetric integer Gram (positive definite,
    // min eigenvalue >= diag - (k-1) >= 3), so all short vectors fit a box.
    IntMat G(k, k);
    for (int i = 0; i < k; ++i)
      G.Set(i, i, diag(rng));
    for (int i = 0; i < k; ++i)
      for (int j = i + 1; j < k; ++j) {
        int e = off(rng);
        G.Set(i, j, e);
        G.Set(j, i, e);
      }
    const Int radius(5 + trial % 12); // <= 16; |coord| <= sqrt(16/3) < 3

    std::vector<IntVec> vs = linalg::EnumerateGramVectorsFloat(G, radius);
    for (const IntVec &y : vs)
      EXPECT_LE(linalg::QuadForm(G, y),
                radius); // exactness of every emitted vector

    // Brute force over [-R, R]^k (R = 5 is safe by the conditioning bound).
    const int R = 5;
    long brute = 0;
    std::vector<int> y(k, -R);
    while (true) {
      bool nonzero = false;
      for (int v : y)
        if (v != 0)
          nonzero = true;
      if (nonzero) {
        IntVec yy(k);
        for (int i = 0; i < k; ++i)
          yy.Set(i, y[i]);
        if (linalg::QuadForm(G, yy) <= radius)
          ++brute;
      }
      int idx = 0;
      for (; idx < k; ++idx) {
        if (++y[idx] <= R)
          break;
        y[idx] = -R;
      }
      if (idx == k)
        break;
    }
    EXPECT_EQ(static_cast<long>(vs.size()), brute) << "trial " << trial;
  }
}

} // namespace
} // namespace antipode::search
