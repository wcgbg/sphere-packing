// Expensive, opt-in verification that P48p has minimal norm exactly 6 (a full
// dim-48 shortest-vector computation). Tagged "manual" so the default test run
// skips it; run explicitly with
//   bazel test -c opt //sphere_packing/lattices:p48pq_prove_test
// It takes 3 or 4 hours.
#include "sphere_packing/lattices/p48pq.h"

#include "sphere_packing/lattices/ternary_codes.h"

#include "gtest/gtest.h"

namespace antipode::lattices {
namespace {

TEST(P48Prove, PlessMinNorm6) {
  P48Lattice p = BuildP48(PlessSymmetryCode(), "P48p", /*prove_min_norm=*/true);
  EXPECT_EQ(p.basis.Rows(), 48);
}

} // namespace
} // namespace antipode::lattices
