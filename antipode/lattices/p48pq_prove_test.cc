// Expensive, opt-in verification that P48p has minimal norm exactly 6 (a full
// dim-48 shortest-vector computation). Tagged "manual" so the default test run
// skips it; run explicitly with
//   bazel test -c opt //antipode:p48_prove_test
#include "antipode/lattices/p48pq.h"

#include "antipode/lattices/ternary_codes.h"

#include "gtest/gtest.h"

namespace antipode {
namespace {

TEST(P48Prove, PlessMinNorm6) {
  P48Lattice p = BuildP48(PlessSymmetryCode(), "P48p", /*prove_min_norm=*/true);
  EXPECT_EQ(p.basis.Rows(), 48);
}

} // namespace
} // namespace antipode
