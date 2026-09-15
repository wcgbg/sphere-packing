#include "sphere_packing/search/shell_pool.h"

#include "sphere_packing/base/exact.h"
#include "sphere_packing/lattices/ambients.h"

#include "gtest/gtest.h"

#include <cstdlib>
#include <set>
#include <string>

namespace antipode::search {
namespace {

ShellPool SignedAxes() {
  ShellPool pool(8);
  pool.BeginShell(Int(1));
  for (long axis = 0; axis < 8; ++axis)
    for (long sign : {-1, 1}) {
      IntVec v(8);
      v.Set(axis, sign);
      pool.Add(v);
    }
  return pool;
}

std::string Key(const IntVec &v) {
  std::string key;
  for (long i = 0; i < v.size(); ++i)
    key += v[i].get_str() + ",";
  return key;
}

TEST(ShellPool, ShuffleShellIsSeededPermutation) {
  const ShellPool original = SignedAxes();
  ShellPool a = SignedAxes();
  ShellPool b = SignedAxes();
  a.ShuffleShell(/*shell_index=*/0, /*seed=*/42);
  b.ShuffleShell(/*shell_index=*/0, /*seed=*/42);

  bool changed = false;
  std::set<std::string> original_set, shuffled_set;
  for (size_t i = 0; i < original.size(); ++i) {
    const IntVec before = original.Get(i);
    const IntVec after = a.Get(i);
    changed = changed || before != after;
    EXPECT_EQ(after, b.Get(i));
    original_set.insert(Key(before));
    shuffled_set.insert(Key(after));
  }
  EXPECT_TRUE(changed);
  EXPECT_EQ(shuffled_set, original_set);
  ASSERT_EQ(a.shells().size(), 1u);
  EXPECT_EQ(a.shells()[0].begin, 0u);
  EXPECT_EQ(a.shells()[0].end, original.size());
  EXPECT_EQ(a.shells()[0].norm2, Int(1));
}

// 2Z^4: a non-Leech ambient (so BuildShellPool takes the enumerate-or-load
// branch) small enough that the enumeration would succeed instantly -- which is
// the point: the CHECK below must fire before any of it runs.
const lattices::Ambient &ScaledZ4() {
  static const IntMat basis = {
      {2, 0, 0, 0}, {0, 2, 0, 0}, {0, 0, 2, 0}, {0, 0, 0, 2}};
  static const lattices::Ambient amb = [] {
    lattices::Ambient a;
    a.name = "TestZ4";
    a.basis = &basis;
    a.scale = Int(1);
    a.mu = Rat(4);
    a.num_minimal_vectors = 8;
    return a;
  }();
  return amb;
}

TEST(ShellPool, RequireCacheRefusesToEnumerate) {
  const char *tmpdir = std::getenv("TEST_TMPDIR");
  ASSERT_NE(tmpdir, nullptr);
  ShellPoolOptions opts;
  opts.shell_norms = {4};
  opts.cache_dir = std::string(tmpdir) + "/no-such-cache-dir";

  // Enumerating the minimal shell costs hours in dim 48, so only
  // build_pool_cache_main (require_cache = false) may reach it.
  EXPECT_DEATH(BuildShellPool(ScaledZ4(), opts), "minimal-shell cache missing");
  opts.cache_dir = ""; // no cache configured at all: same verdict
  EXPECT_DEATH(BuildShellPool(ScaledZ4(), opts), "minimal-shell cache missing");

  opts.require_cache = false;
  const ShellPool pool = BuildShellPool(ScaledZ4(), opts);
  ASSERT_EQ(pool.shells().size(), 1u);
  EXPECT_EQ(pool.size(), 8u); // the 8 vectors of norm 4, cached nowhere
}

TEST(ShellPool, CertifyShellAndCacheRoundTrip) {
  // Skew basis of Z^8 exercises membership independently of coordinate axes.
  IntMat basis = IntMat::Identity(8);
  basis.Set(0, 1, 37);
  const lattices::Ambient amb{"TestZ8", &basis, Int(1), Rat(1), false, 16};
  const ShellPool pool = SignedAxes();
  ValidateMinimalShell(pool, amb);
  const char *tmpdir = std::getenv("TEST_TMPDIR");
  ASSERT_NE(tmpdir, nullptr);
  const std::string path = std::string(tmpdir) + "/roundtrip.pool";
  const auto hash = lattices::AmbientGramHash(basis);
  SaveShellCache(path, hash, pool);
  const ShellPool loaded = LoadShellCache(path, hash, Int(1), 16, 8);
  ValidateMinimalShell(loaded, amb);
  for (size_t i = 0; i < pool.size(); ++i)
    EXPECT_EQ(pool.Get(i), loaded.Get(i));
}

// ValidateMinimalShell CHECKs inside a TBB parallel region, and earlier tests
// in this process leave TBB's worker threads alive, so the default fork()
// death-test style can die without the expected message. The threadsafe style
// re-executes the binary for the death statement instead.
TEST(ShellPool, CertificationRejectsDuplicateDespiteCorrectCountAndNorms) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  const IntMat basis = IntMat::Identity(8);
  const lattices::Ambient amb{"TestZ8", &basis, Int(1), Rat(1), false, 16};
  const ShellPool axes = SignedAxes();
  ShellPool bad(8);
  bad.BeginShell(Int(1));
  for (size_t i = 0; i < axes.size(); ++i)
    bad.Add(axes.Get(i == 0 ? 1 : i));
  EXPECT_DEATH(ValidateMinimalShell(bad, amb), "duplicate shell rows");
}

TEST(ShellPool, CertificationRejectsNonmemberDespiteCorrectCountAndNorms) {
  GTEST_FLAG_SET(death_test_style, "threadsafe");
  ShellPool bad(4);
  bad.BeginShell(Int(4));
  bad.Add(IntVec{1, 1, 1, 1}); // norm 4 but not in 2Z^4
  for (long i = 0; i < 7; ++i) {
    IntVec v(4);
    v.Set(i / 2, i % 2 ? 2 : -2);
    bad.Add(v);
  }
  EXPECT_DEATH(ValidateMinimalShell(bad, ScaledZ4()),
               "not in the ambient lattice");
}

} // namespace
} // namespace antipode::search
