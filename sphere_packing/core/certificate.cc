#include "sphere_packing/core/certificate.h"

#include "sphere_packing/base/published_records.h"
#include "sphere_packing/core/section_spec.h"
#include "sphere_packing/lattices/ambients.h"
#include "sphere_packing/linalg/linalg.h"

#include "absl/log/check.h"
#include "absl/log/log.h"
#include "google/protobuf/text_format.h"

#include <cstdio>
#include <fstream>
#include <sstream>
#include <utility>
#include <vector>

namespace antipode::core {
namespace {

// Relation of delta2 to today's tabulated record; "" (and *record_delta2 = 0)
// when the dimension has no tabulated record.
std::string RelationAgainstRecord(const Rat &delta2, int dim,
                                  Rat *record_delta2) {
  auto rec = base::RecordDelta2(dim);
  if (!rec.has_value()) {
    *record_delta2 = 0;
    return "";
  }
  *record_delta2 = rec->ToRat();
  if (delta2 > *record_delta2)
    return "beats";
  if (delta2 == *record_delta2)
    return "equals";
  return "below";
}

// Lexical validation so malformed files yield nullopt instead of the
// flint_throw the Int/Rat string constructors would raise.
bool IsDecimalInt(const std::string &s) {
  size_t i = (!s.empty() && s[0] == '-') ? 1 : 0;
  if (i == s.size())
    return false;
  for (; i < s.size(); ++i)
    if (s[i] < '0' || s[i] > '9')
      return false;
  return true;
}

// "p" or "p/q" with q a positive decimal integer.
bool IsDecimalRat(const std::string &s) {
  const size_t slash = s.find('/');
  if (slash == std::string::npos)
    return IsDecimalInt(s);
  const std::string den = s.substr(slash + 1);
  return IsDecimalInt(s.substr(0, slash)) && IsDecimalInt(den) &&
         den.find_first_not_of('0') != std::string::npos && den[0] != '-';
}

bool IsValidMatrix(const Certificate::Matrix &m) {
  if (m.cols() < 0)
    return false;
  for (const std::string &row : m.rows()) {
    std::istringstream in(row);
    std::string tok;
    long count = 0;
    while (in >> tok) {
      if (!IsDecimalInt(tok))
        return false;
      ++count;
    }
    if (count != m.cols())
      return false;
  }
  return true;
}

bool IsValidCertificate(const Certificate &cert) {
  if (!cert.has_k_basis() || !cert.has_cluster())
    return false;
  if (!IsValidMatrix(cert.k_basis()) || !IsValidMatrix(cert.cluster()))
    return false;
  if (!IsDecimalRat(cert.beta()) || !IsDecimalRat(cert.det_l()) ||
      !IsDecimalRat(cert.delta2()))
    return false;
  // record_delta2 is set iff a record relation is claimed.
  if (cert.record_relation().empty() != cert.record_delta2().empty())
    return false;
  if (!cert.record_delta2().empty() && !IsDecimalRat(cert.record_delta2()))
    return false;
  // The kissing claim is all-or-none, keyed on its relation string: without
  // one, kissing and record_kissing must be unset (0); with one, the counts
  // must be plausible (a tabulated kissing record is always positive).
  if (cert.kissing_record_relation().empty())
    return cert.kissing() == 0 && cert.record_kissing() == 0;
  return cert.kissing() >= 0 && cert.record_kissing() > 0;
}

} // namespace

Certificate::Matrix MatToProto(const IntMat &m) {
  Certificate::Matrix p;
  p.set_cols(m.Cols());
  for (long i = 0; i < m.Rows(); ++i) {
    std::string row;
    for (long j = 0; j < m.Cols(); ++j) {
      if (j)
        row += ' ';
      row += m(i, j).get_str();
    }
    p.add_rows(std::move(row));
  }
  return p;
}

IntMat MatFromProto(const Certificate::Matrix &p) {
  IntMat m(p.rows_size(), p.cols());
  for (int i = 0; i < p.rows_size(); ++i) {
    std::istringstream in(p.rows(i));
    std::string tok;
    long j = 0;
    for (; in >> tok; ++j) {
      CHECK(j < p.cols()) << "matrix row " << i << " wider than cols";
      m.Set(i, j, Int(tok));
    }
    CHECK(j == p.cols()) << "matrix row " << i << " narrower than cols";
  }
  return m;
}

Certificate MakeCertificate(const PackingSpec &c, const Packing &r,
                            const std::string &ambient,
                            std::optional<long> packing_kissing) {
  Certificate cert;
  cert.set_ambient(ambient);
  cert.set_ambient_gram_hash(lattices::AmbientGramHash(c.lambda_basis));
  cert.set_dim(r.l);
  cert.set_s(r.s);
  cert.set_beta(c.beta.get_str());
  cert.set_det_l(r.det_l.get_str());
  const Rat delta2 = r.delta2.ToRat();
  cert.set_delta2(delta2.get_str());
  cert.set_delta_float(r.delta);
  *cert.mutable_k_basis() = MatToProto(c.k_basis);

  // Cluster dual coordinates y_ij = <u_i, k_j>_actual (exact integers,
  // certified by BuildPacking's S subset M check).
  const long k = c.k_basis.Rows();
  IntMat cluster(static_cast<long>(c.s_points.size()) - 1, k);
  for (size_t i = 1; i < c.s_points.size(); ++i)
    for (long j = 0; j < k; ++j) {
      Rat ip = Dot(c.s_points[i], ToRatVec(c.k_basis.RowVec(j))) / c.scale;
      CHECK(ip.get_den() == 1) << "u_" << i << " not in M";
      cluster.Set(i - 1, j, Int(ip.get_num()));
    }
  *cert.mutable_cluster() = MatToProto(cluster);

  Rat record_delta2;
  const std::string relation =
      RelationAgainstRecord(delta2, r.l, &record_delta2);
  cert.set_record_relation(relation);
  if (!relation.empty())
    cert.set_record_delta2(record_delta2.get_str());
  cert.set_record_source("cohn.mit.edu sphere-packing table (2026-07)");

  if (packing_kissing.has_value()) {
    CHECK_GE(*packing_kissing, 0);
    const std::optional<long> rec = base::RecordKissing(r.l);
    // Same hard-error convention as the search: a kissing claim in an
    // untabulated dimension has no record to relate to.
    CHECK(rec.has_value()) << "kissing claim in dimension " << r.l
                           << " with no tabulated kissing record";
    cert.set_kissing(*packing_kissing);
    cert.set_record_kissing(*rec);
    cert.set_kissing_record_relation(*packing_kissing > *rec    ? "beats"
                                     : *packing_kissing == *rec ? "equals"
                                                                : "below");
  }
  return cert;
}

std::string CertificateBasename(const Certificate &cert) {
  uint64_t h = 1469598103934665603ull; // FNV-1a offset basis
  auto mix = [&h](const std::string &s) {
    for (unsigned char ch : s) {
      h ^= ch;
      h *= 1099511628211ull;
    }
  };
  mix(cert.ambient());
  mix("|" + std::to_string(cert.dim()) + "|");
  for (const std::string &row : cert.k_basis().rows())
    mix(row + ";");
  mix("|");
  for (const std::string &row : cert.cluster().rows())
    mix(row + ";");
  char buf[17];
  std::snprintf(buf, sizeof(buf), "%08x", static_cast<unsigned>(h ^ (h >> 32)));
  return cert.ambient() + "-" + buf;
}

void WriteCertificate(const std::string &path, const Certificate &cert) {
  std::string text;
  CHECK(google::protobuf::TextFormat::PrintToString(cert, &text));
  std::ofstream out(path);
  CHECK(out.good()) << "cannot write " << path;
  out << "# proto-file: sphere_packing/core/certificate.proto\n"
         "# proto-message: antipode.Certificate\n"
      << text;
}

std::optional<Certificate> ReadCertificate(const std::string &path) {
  std::ifstream in(path);
  if (!in.good())
    return std::nullopt;
  std::string text((std::istreambuf_iterator<char>(in)),
                   std::istreambuf_iterator<char>());
  Certificate cert;
  if (!google::protobuf::TextFormat::ParseFromString(text, &cert))
    return std::nullopt;
  if (!IsValidCertificate(cert))
    return std::nullopt;
  return cert;
}

PackingSpec SpecFromCertificate(const Certificate &cert) {
  const lattices::Ambient &amb = lattices::GetAmbient(cert.ambient());

  // Rebuild the construction from the certificate's own data.
  PackingSpec c;
  c.name = cert.ambient() + "-dim" + std::to_string(cert.dim());
  c.lambda_basis = *amb.basis;
  c.scale = amb.scale;
  c.mu = amb.mu;
  c.k_basis = MatFromProto(cert.k_basis());
  c.beta = Rat(cert.beta());
  c.expected_det_l = Rat(cert.det_l());
  c.expected_delta2 = Factored::FromRat(Rat(cert.delta2()));
  c.check_min_norm = amb.check_min_norm;

  // Reconstruct S from the integer dual coordinates: u_i = sum_j y_ij m_j.
  const long n = c.k_basis.Cols();
  std::vector<RatVec> mdual = DualBasisRows(c.k_basis, c.scale);
  const IntMat cluster = MatFromProto(cert.cluster());
  c.s_points.assign(1, RatVec(n));
  for (long i = 0; i < cluster.Rows(); ++i) {
    RatVec u(n);
    for (long j = 0; j < cluster.Cols(); ++j)
      if (!fmpz_is_zero(cluster.Entry(i, j)))      // skip y_ij == 0
        u.AddScaled(mdual[j], Rat(cluster(i, j))); // u += y_ij * m_j
    c.s_points.push_back(std::move(u));
  }
  return c;
}

bool VerifyCertificate(const Certificate &cert) {
  const lattices::Ambient &amb = lattices::GetAmbient(cert.ambient());

  bool ok = true;
  auto expect = [&ok, &cert](bool cond, const std::string &what) {
    if (!cond) {
      LOG(ERROR) << "certificate (" << cert.ambient() << " dim " << cert.dim()
                 << "): " << what;
      ok = false;
    }
  };

  expect(lattices::AmbientGramHash(*amb.basis) == cert.ambient_gram_hash(),
         "ambient Gram hash mismatch");

  PackingSpec c = SpecFromCertificate(cert);
  expect(static_cast<long>(c.s_points.size()) == cert.s(), "s mismatch");

  // Full re-verification: saturation, S in M, pairwise distances, det L,
  // exact delta^2. Structural violations CHECK-fail inside.
  Packing r = BuildPacking(c);
  expect(r.l == cert.dim(), "dimension mismatch");
  expect(r.det_l_matches, "det L mismatch");
  expect(r.delta2_matches, "delta^2 mismatch");
  expect(r.all_match, "construction verification failed");

  // Certificates are point-in-time claims: the relation is re-derived
  // against the certificate's OWN record_delta2, never today's table --
  // otherwise adopting a find into prev_results rots its own certificate
  // (the CLAUDE.md contract). Drift against the live table is only logged.
  const Rat delta2(cert.delta2());
  // An unset relation claims the dimension had no tabulated record;
  // record_delta2 must then be unset too (ReadCertificate enforces this for
  // files, this re-checks in-memory certificates).
  if (cert.record_relation().empty()) {
    expect(cert.record_delta2().empty(),
           "record delta^2 must be unset without a record relation");
  } else {
    const Rat record_delta2(cert.record_delta2());
    std::string relation;
    if (delta2 > record_delta2)
      relation = "beats";
    else if (delta2 == record_delta2)
      relation = "equals";
    else
      relation = "below";
    expect(relation == cert.record_relation(),
           "record relation mismatch: claimed " + cert.record_relation() +
               ", actual " + relation);
  }
  Rat today_record;
  RelationAgainstRecord(delta2, cert.dim(), &today_record);
  const Rat claimed_record =
      cert.record_delta2().empty() ? Rat(0) : Rat(cert.record_delta2());
  if (today_record != claimed_record)
    LOG(WARNING) << "certificate (" << cert.ambient() << "): the dim-"
                 << cert.dim()
                 << " record has moved since this claim was made ("
                 << claimed_record.get_str() << " -> " << today_record.get_str()
                 << "); point-in-time checks only";

  // The kissing claim mirrors the density flow: the relation is re-derived
  // against the certificate's OWN record_kissing (point-in-time), drift
  // against today's table is only logged. The count itself needs the
  // complete minimal shell, which is not part of the certificate -- it is
  // recounted by verify_main --check_kissing, never here.
  if (cert.kissing_record_relation().empty()) {
    expect(cert.kissing() == 0 && cert.record_kissing() == 0,
           "kissing fields must be unset without a kissing record relation");
  } else {
    expect(cert.kissing() >= 0 && cert.record_kissing() > 0,
           "implausible kissing claim values");
    std::string krel;
    if (cert.kissing() > cert.record_kissing())
      krel = "beats";
    else if (cert.kissing() == cert.record_kissing())
      krel = "equals";
    else
      krel = "below";
    expect(krel == cert.kissing_record_relation(),
           "kissing record relation mismatch: claimed " +
               cert.kissing_record_relation() + ", actual " + krel);
    const std::optional<long> today = base::RecordKissing(cert.dim());
    if (!today.has_value() || *today != cert.record_kissing())
      LOG(WARNING) << "certificate (" << cert.ambient() << "): the dim-"
                   << cert.dim()
                   << " kissing record has moved since this claim was made ("
                   << cert.record_kissing() << " -> "
                   << (today.has_value() ? std::to_string(*today) : "none")
                   << "); point-in-time checks only";
  }

  return ok;
}

} // namespace antipode::core
