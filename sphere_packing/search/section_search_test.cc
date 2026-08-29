// M4 tests: shell pools, saturation self-repair, engine truncation, and the
// search-power regression -- annealing chains rediscover the published optima
// from cold starts. The delta^2 records in published_records already ARE the
// published antipode packings in dims 23-19 (A23, V22-tying, A21, A20, A19), so
// "rediscovered" is exactly "ties (or beats) the delta^2 record".
#include "sphere_packing/search/section_search.h"

#include "sphere_packing/base/exact.h"
#include "sphere_packing/base/published_records.h"
#include "sphere_packing/lattices/ambients.h"
#include "sphere_packing/lattices/leech.h"
#include "sphere_packing/linalg/linalg.h"
#include "sphere_packing/search/cluster_engine.h"
#include "sphere_packing/search/shell_pool.h"

#include "gtest/gtest.h"

#include <cmath>
#include <cstdlib>
#include <set>
#include <string>

namespace antipode::search {
namespace {

const lattices::Ambient &Leech() { return lattices::GetAmbient("Leech"); }

// Shared test pool: full minimal shell, modest sampled norm-6/8 shells.
const ShellPool &TestPool() {
  static const ShellPool pool = [] {
    ShellPoolOptions opts;
    opts.cap_per_shell = 5000;
    opts.seed = 7;
    return BuildShellPool(Leech(), opts);
  }();
  return pool;
}

std::string Key(const IntVec &v) {
  std::string s;
  for (long d = 0; d < v.size(); ++d)
    s += v[d].get_str() + ",";
  return s;
}

TEST(ShellPool, LeechShellsAreGenuine) {
  const ShellPool &pool = TestPool();
  ASSERT_EQ(pool.shells().size(), 3u);

  const ShellPool::Shell &min = pool.shells()[0];
  EXPECT_EQ(min.norm2, Int(32));
  EXPECT_EQ(min.end - min.begin, 196560u); // the full cached shell

  std::set<std::string> seen;
  for (size_t si = 1; si < pool.shells().size(); ++si) {
    const ShellPool::Shell &sh = pool.shells()[si];
    EXPECT_EQ(sh.end - sh.begin, 5000u) << "shell " << si;
    for (size_t i = sh.begin; i < sh.end; i += 97) {
      const IntVec v = pool.Get(i);
      EXPECT_EQ(Norm2(v), sh.norm2);
      EXPECT_TRUE(lattices::InLeech(v));
      EXPECT_TRUE(seen.insert(Key(v)).second) << "duplicate pool vector";
    }
  }
}

TEST(ShellPool, ShellBiasedSampling) {
  const ShellPool &pool = TestPool();
  std::mt19937_64 rng(1);
  // With weights {0, 1, 0} every draw lands in the norm-6 shell.
  for (int t = 0; t < 50; ++t) {
    size_t i = pool.SampleIndex(rng, {0.0, 1.0, 0.0});
    EXPECT_EQ(pool.ShellOf(i).norm2, Int(48));
  }
}

TEST(ShellPool, ShellCacheRoundTrip) {
  const char *tmpdir = std::getenv("TEST_TMPDIR");
  ASSERT_NE(tmpdir, nullptr);
  const std::string path = std::string(tmpdir) + "/cache/minshell.pool";

  // A tiny "minimal shell" of genuine Leech vectors.
  ShellPool pool(24);
  pool.BeginShell(Int(32));
  for (size_t i = 0; i < 100; ++i)
    pool.Add(TestPool().Get(i * 31));
  SaveShellCache(path, /*basis_hash=*/0xabcdef, pool);

  const ShellPool loaded = LoadShellCache(path, 0xabcdef, Int(32), 100, 24);
  ASSERT_EQ(loaded.size(), 100u);
  for (size_t i = 0; i < 100; ++i)
    EXPECT_EQ(loaded.Get(i), pool.Get(i));

  // A missing file or a stale/foreign header is fatal, never a silent miss.
  EXPECT_DEATH(LoadShellCache(path, 0x123456, Int(32), 100, 24),
               "different ambient basis");
  EXPECT_DEATH(LoadShellCache(path, 0xabcdef, Int(48), 100, 24),
               "norm mismatch");
  EXPECT_DEATH(LoadShellCache(path, 0xabcdef, Int(32), 99, 24),
               "row count mismatch");
  EXPECT_DEATH(LoadShellCache(path + ".missing", 0xabcdef, Int(32), 100, 24),
               "minimal-shell cache missing");
}

TEST(SaturatedSection, RepairsNonSaturatedTuple) {
  const lattices::Ambient &amb = Leech();
  const IntVec v = TestPool().Get(0); // a minimal vector
  IntMat doubled(1, v.size());
  for (long d = 0; d < v.size(); ++d)
    doubled.Set(0, d, v[d] * 2);

  // Z*(2v) is index 2 in the full section Z*v; saturation must repair it.
  const IntMat sat = SaturatedSection(*amb.basis, doubled);
  ASSERT_EQ(sat.Rows(), 1);
  EXPECT_EQ(Norm2(sat.RowVec(0)), Int(32));

  // Idempotence: saturating a saturated section changes nothing but basis.
  const IntMat again = SaturatedSection(*amb.basis, sat);
  ASSERT_EQ(again.Rows(), 1);
  EXPECT_EQ(linalg::Gram(again), linalg::Gram(sat));
}

TEST(SaturatedSection, DropsRankDeficientTuples) {
  const lattices::Ambient &amb = Leech();
  const IntVec v = TestPool().Get(42);
  IntMat tuple(2, v.size());
  tuple.SetRow(0, v);
  tuple.SetRow(1, v); // duplicate row: rank 1
  EXPECT_EQ(SaturatedSection(*amb.basis, tuple).Rows(), 1);
}

TEST(ClusterEngine, MaxPointsTruncationIsALowerBound) {
  // The dim-20 section Gram 5I - J: full engine finds the regular 4-simplex
  // (s = 5, beta = 2/5). A tight max_points cap must yield a smaller-or-equal
  // score and flag the truncation.
  const IntMat g = {
      {4, -1, -1, -1}, {-1, 4, -1, -1}, {-1, -1, 4, -1}, {-1, -1, -1, 4}};
  const ClusterResult full = MaximizeCluster(g, Rat(4), 20);
  EXPECT_FALSE(full.truncated);
  EXPECT_EQ(full.s, 5);
  EXPECT_EQ(full.beta, Rat(2, 5));

  ClusterOptions opts;
  opts.max_points = 2;
  const ClusterResult cut = MaximizeCluster(g, Rat(4), 20, opts);
  EXPECT_TRUE(cut.truncated);
  EXPECT_LE(cut.delta2, full.delta2);
  EXPECT_GE(cut.s, 1);

  // Same contract for the clique node budget: a genuine (possibly smaller)
  // cluster, flagged as a lower bound.
  ClusterOptions copts;
  copts.max_clique_nodes = 1;
  const ClusterResult ccut = MaximizeCluster(g, Rat(4), 20, copts);
  EXPECT_TRUE(ccut.truncated);
  EXPECT_LE(ccut.delta2, full.delta2);
  EXPECT_GE(ccut.s, 1);
}

// The published packing in each of these dimensions IS the tabulated delta^2
// record, so rediscovery = tying it (beating it would be a new record; flagged,
// and the campaign binary would certify it).
void ExpectRediscoversDelta2Record(int k, long iters, int chains) {
  SectionSearchOptions opts;
  opts.k = k;
  opts.iters = iters;
  // A finite batch: the open-ended sequence's first `chains` chains.
  for (int c = 0; c < chains; ++c)
    opts.chain_indices.push_back(c);
  opts.seed = 12345;
  opts.top_keep = 8;
  const SectionSearchResult res = RunSectionSearch(Leech(), TestPool(), opts);
  ASSERT_FALSE(res.top.empty());
  const ScoredSection &best = res.top[0];
  EXPECT_TRUE(best.ties_delta2_record || best.beats_delta2_record)
      << "dim " << res.dim
      << ": best delta = " << std::sqrt(best.delta2.get_d())
      << " vs delta^2 record " << std::sqrt(res.delta2_record.get_d())
      << " (s = " << best.s << ", beta = " << best.beta.get_str() << ")";
  if (best.beats_delta2_record)
    ADD_FAILURE()
        << "dim " << res.dim
        << ": the section search BEAT the delta^2 record in a unit test -- run "
           "binary and certify this: delta^2 = "
        << best.delta2.get_str();
}

TEST(SectionSearch, RediscoversA23) {
  ExpectRediscoversDelta2Record(1, 200, 2);
}

TEST(SectionSearch, RediscoversV22) {
  ExpectRediscoversDelta2Record(2, 1500, 4);
}

TEST(SectionSearch, RediscoversA21) {
  ExpectRediscoversDelta2Record(3, 1000, 4);
}

TEST(SectionSearch, StatsAndMemoBehave) {
  SectionSearchOptions opts;
  opts.k = 2;
  opts.iters = 200;
  opts.chain_indices = {0, 1};
  opts.seed = 99;
  const SectionSearchResult res = RunSectionSearch(Leech(), TestPool(), opts);
  EXPECT_GT(res.evals, 0);
  EXPECT_GT(res.memo_hits, 0); // k = 2 revisits sections constantly
  EXPECT_EQ(res.proposals, 200 * 2);
  EXPECT_EQ(res.dim, 22);
  // Nav scores are SimplexScore lower bounds (flagged truncated), but every
  // reported top find must be exactly re-scored by the full engine --
  // truncated cleared, Gram matching basis, cluster stored ((s-1) x k).
  ASSERT_FALSE(res.top.empty());
  for (const ScoredSection &f : res.top) {
    EXPECT_FALSE(f.truncated);
    EXPECT_EQ(f.k_gram, linalg::ActualGram(f.k_basis, Leech().scale));
    EXPECT_GT(f.delta2, Rat(0));
    EXPECT_EQ(f.cluster.Rows() + 1, f.s);
    EXPECT_EQ(f.cluster.Cols(), 2);
  }
  // The engine is deterministic: re-running it with the final-pass options
  // must reproduce the stored cluster exactly (the CHECK section_search_main's
  // CertifyFind and its kissing claims rely on).
  ClusterOptions copts;
  copts.beta_cap = res.top[0].scored_beta_cap;
  copts.delta2_record = base::RecordDelta2(res.dim);
  copts.max_points = opts.final_max_points;
  copts.max_clique_nodes = opts.final_clique_nodes;
  const ClusterResult r =
      MaximizeCluster(res.top[0].k_gram, Leech().mu, res.dim, copts);
  EXPECT_EQ(r.delta2, res.top[0].delta2);
  EXPECT_EQ(r.cluster, res.top[0].cluster);
}

// chain_indices replays exactly the listed chains: a chain's trajectory
// depends only on (seed, index) and the pool, never on which other chains
// run, and the top list's (delta2, key) tiebreak is scheduling-independent --
// so a single listed chain is a strict subset of the {0, 1} run's work.
TEST(SectionSearch, OnlyChainsReplaysExactly) {
  SectionSearchOptions opts;
  opts.k = 2;
  opts.iters = 200;
  opts.chain_indices = {0, 1};
  opts.seed = 99;
  const SectionSearchResult full = RunSectionSearch(Leech(), TestPool(), opts);
  EXPECT_EQ(full.proposals, 200 * 2);

  SectionSearchOptions one = opts;
  one.chain_indices = {1};
  const SectionSearchResult single = RunSectionSearch(Leech(), TestPool(), one);
  EXPECT_EQ(single.proposals, 200);
  ASSERT_FALSE(single.top.empty());
  EXPECT_LE(single.top[0].delta2, full.top[0].delta2);
}

// The memo is a bounded cache (its unbounded predecessor OOMed multi-hour
// campaign runs): a tiny cap must change the memo statistics only, never
// the reported sections. Scores are deterministic per section, so a chain's
// trajectory is identical whether a score came from the memo or a re-eval,
// and the top list dedups re-inserted sections by exact Gram key.
TEST(SectionSearch, BoundedMemoKeepsResults) {
  SectionSearchOptions opts;
  opts.k = 2;
  opts.iters = 200;
  opts.chain_indices = {0, 1};
  opts.seed = 99;
  SectionSearchOptions unopts = opts;
  unopts.memo_max_entries = 0; // unbounded
  const SectionSearchResult unbounded =
      RunSectionSearch(Leech(), TestPool(), unopts);
  SectionSearchOptions bopts = opts;
  bopts.memo_max_entries = 64; // tiny: one entry per shard generation
  const SectionSearchResult bounded =
      RunSectionSearch(Leech(), TestPool(), bopts);

  EXPECT_EQ(bounded.proposals, unbounded.proposals);
  ASSERT_EQ(bounded.top.size(), unbounded.top.size());
  for (size_t i = 0; i < bounded.top.size(); ++i) {
    EXPECT_EQ(bounded.top[i].delta2, unbounded.top[i].delta2);
    EXPECT_EQ(bounded.top[i].k_gram, unbounded.top[i].k_gram);
  }
  // Eviction only ever converts hits into re-evals.
  EXPECT_LE(bounded.memo_hits, unbounded.memo_hits);
  EXPECT_GE(bounded.evals, unbounded.evals);
}

} // namespace
} // namespace antipode::search
