// Independent certificate verifier: rebuilds each certificate's ambient from
// scratch and re-runs the full exact verification. No search result is real
// until this binary accepts its certificate.
//
//   bazel run -c opt //antipode/cli:verify_main -- <cert.txtpb> [<cert.txtpb> ...]
#include "antipode/cli/logging.h"
#include "antipode/core/certificate.h"

#include "absl/log/log.h"

int main(int argc, char **argv) {
  const antipode::ScopedLogging logging(argv[0]);
  if (argc < 2) {
    LOG(ERROR) << "usage: verify_main <certificate.txtpb> ...";
    return 2;
  }
  bool all_ok = true;
  for (int i = 1; i < argc; ++i) {
    auto cert = antipode::ReadCertificate(argv[i]);
    if (!cert.has_value()) {
      LOG(INFO) << argv[i] << ": REJECT (malformed certificate)";
      all_ok = false;
      continue;
    }
    bool ok = antipode::VerifyCertificate(*cert);
    LOG(INFO) << argv[i] << ": " << (ok ? "ACCEPT" : "REJECT") << " (dim "
              << cert->dim() << ", delta ~ "
              << cert->delta_float() << ", "
              << (cert->record_relation().empty() ? "no"
                                                  : cert->record_relation())
              << " record)";
    all_ok &= ok;
  }
  return all_ok ? 0 : 1;
}
