#include "sphere_packing/base/exact.h"
#include "sphere_packing/core/certificate.h"

#include "sphere_packing/core/leech_packings.h"
#include "sphere_packing/core/packing.h"
#include "sphere_packing/core/section_spec.h"
#include "sphere_packing/lattices/leech.h"

#include "gtest/gtest.h"

#include <cstdlib>
#include <fstream>
#include <string>

namespace antipode::core {
namespace {

std::string TempPath(const std::string &name) {
  const char *dir = std::getenv("TEST_TMPDIR");
  return std::string(dir ? dir : "/tmp") + "/" + name;
}

// One shared V20 certificate (Leech ambient only -- fast).
const Certificate &V20Cert() {
  static const Certificate cert = [] {
    PackingSpec c = MakeV20();
    Packing r = BuildPacking(c);
    EXPECT_TRUE(r.all_match);
    return MakeCertificate(c, r, "Leech");
  }();
  return cert;
}

TEST(Certificate, Delta2ClaimRoundTripAndVerify) {
  const Certificate &cert = V20Cert();
  // V20 is below the current dim-20 delta^2 record (Wang25's A20).
  EXPECT_EQ(cert.delta2_record_relation(), "below");
  EXPECT_EQ(cert.s(), 4);
  EXPECT_EQ(cert.dim(), 20);

  const std::string path = TempPath("v20.cert.txtpb");
  WriteCertificate(path, cert);
  auto read = ReadCertificate(path);
  ASSERT_TRUE(read.has_value());
  EXPECT_EQ(read->ambient(), cert.ambient());
  EXPECT_EQ(read->ambient_gram_hash(), cert.ambient_gram_hash());
  EXPECT_EQ(Rat(read->beta()), Rat(cert.beta()));
  EXPECT_EQ(Rat(read->det_l()), Rat(cert.det_l()));
  EXPECT_EQ(Rat(read->delta2()), Rat(cert.delta2()));
  EXPECT_EQ(MatFromProto(read->k_basis()), MatFromProto(cert.k_basis()));
  EXPECT_EQ(MatFromProto(read->cluster()), MatFromProto(cert.cluster()));
  EXPECT_EQ(read->delta2_record_relation(), cert.delta2_record_relation());
  EXPECT_EQ(Rat(read->delta2_record()), Rat(cert.delta2_record()));

  EXPECT_TRUE(VerifyCertificate(*read));
}

// V20 with a kissing claim: 15360 is its translate-0 contact count
// (search/contacts_test); any exact count works here -- the certificate
// records the claim as given.
const Certificate &V20KissingCert() {
  static const Certificate cert = [] {
    PackingSpec c = MakeV20();
    Packing r = BuildPacking(c);
    EXPECT_TRUE(r.all_match);
    return MakeCertificate(c, r, "Leech", 15360);
  }();
  return cert;
}

// The kissing claim round-trips and is verified point-in-time against the
// certificate's own kissing_record.
TEST(Certificate, KissingClaimRoundTripAndVerify) {
  const Certificate &cert = V20KissingCert();
  EXPECT_EQ(cert.kissing(), 15360);
  EXPECT_EQ(cert.kissing_record(), 19448); // dim-20 kissing record
  EXPECT_EQ(cert.kissing_record_relation(), "below");

  const std::string path = TempPath("v20_kissing.cert.txtpb");
  WriteCertificate(path, cert);
  auto read = ReadCertificate(path);
  ASSERT_TRUE(read.has_value());
  EXPECT_EQ(read->kissing(), 15360);
  EXPECT_EQ(read->kissing_record(), 19448);
  EXPECT_EQ(read->kissing_record_relation(), "below");
  EXPECT_TRUE(VerifyCertificate(*read));
}

TEST(Certificate, RejectsTamperedKissingRelation) {
  Certificate cert = V20KissingCert();
  cert.set_kissing_record_relation("beats"); // 15360 < 19448
  EXPECT_FALSE(VerifyCertificate(cert));
}

// A kissing count without its relation/record twin fields is structurally
// malformed (the all-or-none rule): rejected both at read time and by the
// in-memory verifier.
TEST(Certificate, RejectsKissingWithoutRelation) {
  Certificate cert = V20Cert();
  cert.set_kissing(15360);
  const std::string path = TempPath("v20_bad_kissing.cert.txtpb");
  WriteCertificate(path, cert);
  EXPECT_FALSE(ReadCertificate(path).has_value());
  EXPECT_FALSE(VerifyCertificate(cert));
}

TEST(Certificate, RejectsTamperedDelta2) {
  Certificate cert = V20Cert();
  // Inflate the claimed density.
  cert.set_delta2((Rat(cert.delta2()) * Rat(2)).get_str());
  EXPECT_FALSE(VerifyCertificate(cert));
}

TEST(Certificate, RejectsTamperedDelta2RecordRelation) {
  Certificate cert = V20Cert();
  cert.set_delta2_record_relation(
      "beats"); // V20 does not beat the dim-20 delta^2 record
  EXPECT_FALSE(VerifyCertificate(cert));
}

TEST(Certificate, RejectsTamperedAmbientHash) {
  Certificate cert = V20Cert();
  cert.set_ambient_gram_hash(cert.ambient_gram_hash() ^ 1);
  EXPECT_FALSE(VerifyCertificate(cert));
}

// M9: a bare-section certificate (s = 1, empty 0 x k cluster matrix) must
// round-trip and re-verify -- this is the shape every pure densest-section
// delta^2 record uses. Leech, K = one minimal vector: det K = 4, dim 23,
// delta^2 = (mu/4)^23 / 4 = 1/4.
TEST(Certificate, SectionOnlyRoundTrip) {
  IntMat k_basis = IntMat::FromRows({lattices::LeechMinimalVectors()[0]});
  PackingSpec c = MakeBareSectionSpec(
      "test-sec-dim23", lattices::LeechBasis(), Int(8), Rat(4), k_basis, Rat(4),
      Factored::FromRat(Rat(1, 4)), /*check_min_norm=*/true);
  Packing r = BuildPacking(c);
  ASSERT_TRUE(r.all_match);
  EXPECT_EQ(r.s, 1);

  Certificate cert = MakeCertificate(c, r, "Leech");
  EXPECT_EQ(cert.s(), 1);
  EXPECT_EQ(cert.cluster().rows_size(), 0);
  EXPECT_EQ(cert.cluster().cols(), 1);

  const std::string path = TempPath("section_only.cert.txtpb");
  WriteCertificate(path, cert);
  auto read = ReadCertificate(path);
  ASSERT_TRUE(read.has_value());
  EXPECT_EQ(read->s(), 1);
  EXPECT_EQ(read->cluster().rows_size(), 0);
  EXPECT_EQ(read->cluster().cols(), 1);
  EXPECT_EQ(MatFromProto(read->k_basis()), MatFromProto(cert.k_basis()));
  EXPECT_TRUE(VerifyCertificate(*read));
}

// A certificate whose cluster field is absent entirely (e.g. a truncated
// file that still parses as a text proto) is structurally malformed and must
// be rejected at read time -- distinct from a present 0-row cluster, which
// SectionOnlyRoundTrip proves valid.
TEST(Certificate, RejectsMissingCluster) {
  Certificate cert = V20Cert();
  cert.clear_cluster();
  const std::string path = TempPath("v20_no_cluster.cert.txtpb");
  WriteCertificate(path, cert);
  EXPECT_FALSE(ReadCertificate(path).has_value());
}

TEST(Certificate, RejectsMalformedFile) {
  const std::string path = TempPath("garbage.cert.txtpb");
  {
    std::ofstream out(path);
    out << "not a certificate\n";
  }
  EXPECT_FALSE(ReadCertificate(path).has_value());
}

} // namespace
} // namespace antipode::core
