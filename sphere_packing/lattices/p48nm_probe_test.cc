// Manual probe that P48n and P48m have no vector shorter than 6 (the minimal
// norm the Nebe--Sloane catalogue claims for both). There is no ternary-code
// construction proof here (unlike P48p/P48q), so -- exactly like the Gamma72
// trust model -- this runs a large-budget Schnorr-Euchner probe from a
// BKZ-40-reduced basis: a vector of norm <= 4, if one existed, would almost
// certainly surface early, so a clean budget exhaustion is strong evidence
// (not proof) for minimum 6.
//
//   bazel test -c opt //sphere_packing/lattices:p48nm_probe_test
#include "sphere_packing/lattices/p48nm.h"

#include "sphere_packing/base/exact.h"
#include "sphere_packing/linalg/lattice_ops.h"

#include "gtest/gtest.h"

namespace antipode::lattices {
namespace {

TEST(P48nmProbe, NoVectorShorterThan6) {
  for (const Extremal48 &lat : {BuildP48n(), BuildP48m()}) {
    // Actual norm < 6 means (norms are even) actual norm <= 4.
    const linalg::ShortVectorProbe p =
        linalg::ProbeShortVector(lat.basis, Int(4) * lat.scale,
                                 /*node_budget=*/2'000'000'000);
    EXPECT_FALSE(p.found) << lat.name << " would NOT have minimal norm 6!";
  }
}

} // namespace
} // namespace antipode::lattices
