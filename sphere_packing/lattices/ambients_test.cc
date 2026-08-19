// The ambient registry: caching, the (n, mu) cross-check, and the scaled
// minimal norm. Leech only -- it builds in seconds, where the four P48
// ambients cost minutes of BKZ each and live in ambients_p48_test (manual).
#include "sphere_packing/lattices/ambients.h"

#include "sphere_packing/base/exact.h"

#include "gtest/gtest.h"

namespace antipode::lattices {
namespace {

TEST(Ambients, LeechParameters) {
  const Ambient &a = GetAmbient("Leech");
  EXPECT_EQ(a.name, "Leech");
  EXPECT_EQ(a.basis->Rows(), 24);
  EXPECT_EQ(a.basis->Cols(), 24);
  EXPECT_EQ(a.scale, Int(8));
  EXPECT_EQ(a.mu, Rat(4));
  EXPECT_EQ(a.num_minimal_vectors, 196560);
  // Leech's minimal norm is proved from the defining congruences, so
  // BuildPacking re-verifies it rather than trusting a catalogue.
  EXPECT_TRUE(a.check_min_norm);
}

// GetAmbient builds once and caches: the second call must hand back the very
// same basis object, not an equal copy. A search that rebuilt P48 per lookup
// would cost minutes per call.
TEST(Ambients, IsCached) {
  EXPECT_EQ(GetAmbient("Leech").basis, GetAmbient("Leech").basis);
}

// GetAmbientParams answers (n, mu) from a table without building anything;
// Checked() asserts the built ambient agrees with it on every GetAmbient.
// This test pins the table itself against the built lattice.
TEST(Ambients, ParamsAgreeWithBuiltLattice) {
  const AmbientParams p = GetAmbientParams("Leech");
  const Ambient &a = GetAmbient("Leech");
  EXPECT_EQ(p.n, a.basis->Rows());
  EXPECT_EQ(p.mu, a.mu);
  for (const char *name : {"P48p", "P48q", "P48n", "P48m"}) {
    const AmbientParams q = GetAmbientParams(name);
    EXPECT_EQ(q.n, 48) << name;
    EXPECT_EQ(q.mu, Rat(6)) << name;
  }
}

// mu * scale is the radius the shell enumerators and the pool cache are keyed
// on; it must be an exact integer for every ambient.
TEST(Ambients, ScaledMinNormIsIntegral) {
  EXPECT_EQ(ScaledMinNorm(GetAmbient("Leech")), Int(32)); // 4 * 8
}

// The Gram hash is the identity a certificate is written against: if it moves,
// every checked-in certificate for that ambient is rejected by verify_main.
// No Leech certificate ships, so unlike the four P48 values in
// ambients_p48_test this literal is a snapshot rather than external ground
// truth -- it still catches an accidental change to the hash function.
TEST(Ambients, LeechGramHashIsStable) {
  EXPECT_EQ(AmbientGramHash(*GetAmbient("Leech").basis),
            9207201917720216169ull);
}

} // namespace
} // namespace antipode::lattices
