#include "antipode/search/pools.h"

#include "antipode/base/exact.h"

#include "gtest/gtest.h"

#include <set>
#include <string>

namespace antipode::search {
namespace {

VectorPool SignedAxes() {
  VectorPool pool(8);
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

TEST(Pools, ShuffleShellIsSeededPermutation) {
  const VectorPool original = SignedAxes();
  VectorPool a = SignedAxes();
  VectorPool b = SignedAxes();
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

} // namespace
} // namespace antipode::search
