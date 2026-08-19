// tags = ["manual"]: building the four P48 ambients costs minutes of BKZ each.
//
// This pins AmbientGramHash for every P48 ambient. Those four numbers are the
// identity each checked-in certificate was written against: certificate.cc's
// VerifyCertificate compares the certificate's ambient_gram_hash against a
// freshly rebuilt lattice, so if a value here moves, every certificate for
// that ambient is rejected. The literals below are not computed here -- they
// are transcribed from the shipped certificates in packings_out/, which makes
// them external ground truth rather than a self-fulfilling snapshot.
#include "sphere_packing/lattices/ambients.h"

#include "sphere_packing/base/exact.h"

#include "gtest/gtest.h"

namespace antipode::lattices {
namespace {

TEST(AmbientsP48, GramHashesAreStable) {
  struct Pinned {
    const char *name;
    uint64_t hash; // from packings_out/**/*.cert.txtpb: ambient_gram_hash
  };
  const Pinned kPinned[] = {
      {"P48p", 2230501889437819671ull},
      {"P48q", 2834123387974750677ull},
      {"P48n", 4179073908888086978ull},
      {"P48m", 8499381391812367067ull},
  };
  for (const Pinned &p : kPinned)
    EXPECT_EQ(AmbientGramHash(*GetAmbient(p.name).basis), p.hash) << p.name;
}

TEST(AmbientsP48, ParametersAndScaledMinNorm) {
  for (const char *name : {"P48p", "P48q", "P48n", "P48m"}) {
    const Ambient &a = GetAmbient(name);
    EXPECT_EQ(a.basis->Rows(), 48) << name;
    EXPECT_EQ(a.mu, Rat(6)) << name;
    EXPECT_EQ(a.num_minimal_vectors, 52416000) << name;
    // Minimal norm comes from the published construction/catalogue, so
    // BuildPacking must not attempt the dim-48 empty-ball check.
    EXPECT_FALSE(a.check_min_norm) << name;
    EXPECT_EQ(ScaledMinNorm(a), Int(6) * a.scale) << name;
  }
  // P48p/q are built from ternary codes in units 1/(2 sqrt 3); P48n/m are
  // coordinatized through orthogonal frames at scale 96.
  EXPECT_EQ(GetAmbient("P48p").scale, Int(12));
  EXPECT_EQ(GetAmbient("P48q").scale, Int(12));
  EXPECT_EQ(GetAmbient("P48n").scale, Int(96));
  EXPECT_EQ(GetAmbient("P48m").scale, Int(96));
}

} // namespace
} // namespace antipode::lattices
