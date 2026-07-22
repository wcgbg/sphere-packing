// Converts legacy "antipode-certificate v1" text certificates to the
// text-proto format (*.cert.txtpb) next to each input. Contains a frozen
// copy of the legacy parser. The legacy name and "none" record sentinel are
// dropped (the proto reserves the name field; an unknown record is unset),
// everything else is carried over verbatim; the output is re-read with the
// new ReadCertificate and CHECKed byte-identical in serialized form. The
// converted certificate still needs verify_main -- this tool only
// transcribes.
//
//   bazel run -c opt //antipode/cli:migrate_cert_main -- <cert.txt> ...
#include "antipode/cli/logging.h"
#include "antipode/core/certificate.h"

#include "absl/log/check.h"
#include "absl/log/log.h"

#include <fstream>
#include <optional>
#include <string>

namespace antipode {
namespace {

constexpr const char *kLegacyHeader = "antipode-certificate v1";

// Legacy key-prefixed matrix reader ("key: R x C" then R*C tokens), filling
// the proto's row-string encoding directly.
bool ReadMat(std::istream &in, const std::string &expect_key,
             Certificate::Matrix *m) {
  std::string key, x;
  long r = 0, c = 0;
  if (!(in >> key) || key != expect_key + ":")
    return false;
  if (!(in >> r >> x >> c) || x != "x" || r < 0 || c < 0)
    return false;
  m->Clear();
  m->set_cols(c);
  for (long i = 0; i < r; ++i) {
    std::string row;
    for (long j = 0; j < c; ++j) {
      std::string tok;
      if (!(in >> tok))
        return false;
      if (j)
        row += ' ';
      row += tok;
    }
    m->add_rows(std::move(row));
  }
  return true;
}

// Legacy "key: value" reader (value = one extraction token).
bool ReadKV(std::istream &in, const std::string &expect_key,
            std::string *value) {
  std::string key;
  if (!(in >> key) || key != expect_key + ":")
    return false;
  return static_cast<bool>(in >> *value);
}

std::optional<Certificate> ReadLegacyCertificate(const std::string &path) {
  std::ifstream in(path);
  if (!in.good())
    return std::nullopt;
  std::string line;
  if (!std::getline(in, line) || line != kLegacyHeader)
    return std::nullopt;
  Certificate cert;
  std::string v;
  if (!ReadKV(in, "name", &v)) // dropped: the proto reserves "name"
    return std::nullopt;
  if (!ReadKV(in, "ambient", &v))
    return std::nullopt;
  cert.set_ambient(v);
  if (!ReadKV(in, "ambient_gram_hash", &v))
    return std::nullopt;
  cert.set_ambient_gram_hash(std::stoull(v));
  if (!ReadKV(in, "dim", &v))
    return std::nullopt;
  cert.set_dim(std::stoi(v));
  if (!ReadKV(in, "s", &v))
    return std::nullopt;
  cert.set_s(std::stol(v));
  if (!ReadKV(in, "beta", &v))
    return std::nullopt;
  cert.set_beta(v);
  if (!ReadKV(in, "det_l", &v))
    return std::nullopt;
  cert.set_det_l(v);
  if (!ReadKV(in, "delta2", &v))
    return std::nullopt;
  cert.set_delta2(v);
  if (!ReadKV(in, "delta_float", &v))
    return std::nullopt;
  cert.set_delta_float(std::stod(v));
  if (!ReadKV(in, "record_relation", &v))
    return std::nullopt;
  const std::string relation = v;
  if (!ReadKV(in, "record_delta2", &v))
    return std::nullopt;
  // The legacy "none" sentinel (with record_delta2 = 0) becomes the proto3
  // default: both fields unset.
  if (relation != "none") {
    cert.set_record_relation(relation);
    cert.set_record_delta2(v);
  }
  // record_source is free text to end of line; skip the key then read line.
  std::string key;
  if (!(in >> key) || key != "record_source:")
    return std::nullopt;
  std::getline(in, v);
  if (!v.empty() && v[0] == ' ')
    v.erase(0, 1);
  cert.set_record_source(v);
  if (!ReadMat(in, "k_basis", cert.mutable_k_basis()))
    return std::nullopt;
  if (!ReadMat(in, "cluster", cert.mutable_cluster()))
    return std::nullopt;
  return cert;
}

} // namespace
} // namespace antipode

int main(int argc, char **argv) {
  const antipode::ScopedLogging logging(argv[0]);
  if (argc < 2) {
    LOG(ERROR) << "usage: migrate_cert_main <cert.txt> ...";
    return 2;
  }
  for (int i = 1; i < argc; ++i) {
    const std::string in_path = argv[i];
    auto cert = antipode::ReadLegacyCertificate(in_path);
    CHECK(cert.has_value()) << in_path << ": malformed legacy certificate";
    constexpr std::string_view kOld = ".cert.txt";
    CHECK(in_path.ends_with(kOld)) << in_path;
    const std::string out_path =
        in_path.substr(0, in_path.size() - kOld.size()) + ".cert.txtpb";
    antipode::WriteCertificate(out_path, *cert);
    auto back = antipode::ReadCertificate(out_path);
    CHECK(back.has_value()) << out_path << ": new reader rejected the output";
    CHECK(back->SerializeAsString() == cert->SerializeAsString())
        << in_path << ": round-trip through " << out_path
        << " changed the certificate";
    LOG(INFO) << in_path << " -> " << out_path;
  }
  return 0;
}
