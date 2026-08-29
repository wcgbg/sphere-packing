#include "sphere_packing/cli/emit_packing.h"

#include "sphere_packing/search/contacts.h"
#include "sphere_packing/search/shell_pool.h"

#include "absl/log/check.h"
#include "absl/log/log.h"

#include <filesystem>

namespace antipode::cli {

std::vector<long> CountKissing(const lattices::Ambient &amb,
                               const std::vector<core::PackingSpec> &specs,
                               const std::string &pool_cache_dir) {
  std::vector<search::ContactJob> jobs;
  jobs.reserve(specs.size());
  for (const core::PackingSpec &c : specs)
    jobs.push_back(
        search::MakeContactJob(c.k_basis, c.scale, c.s_points, c.mu, c.beta));
  const Int mu_scaled = lattices::ScaledMinNorm(amb);
  search::ShellPool pool = search::LoadShellCache(
      search::ShellCachePath(pool_cache_dir, amb.name),
      lattices::AmbientGramHash(*amb.basis), mu_scaled, amb.num_minimal_vectors,
      static_cast<int>(amb.basis->Cols()));
  LOG(INFO) << "scanning " << pool.size() << " " << amb.name
            << " minimal vectors for " << jobs.size() << " packing(s)";
  search::ScanMinimalShell(pool, amb.num_minimal_vectors, jobs);
  std::vector<long> kissing;
  kissing.reserve(jobs.size());
  for (const search::ContactJob &job : jobs)
    kissing.push_back(search::PackingKissingNumber(job));
  return kissing;
}

EmittedCertificate EmitCertificate(const core::PackingSpec &spec,
                                   const core::Packing &packing,
                                   const std::string &ambient_name,
                                   std::optional<long> kissing,
                                   const std::string &cert_dir,
                                   const std::string &basename) {
  EmittedCertificate out;
  out.cert = core::MakeCertificate(spec, packing, ambient_name, kissing);
  const std::string name =
      basename.empty() ? core::CertificateBasename(out.cert) : basename;
  std::filesystem::create_directories(cert_dir);
  out.path = cert_dir + "/" + name + ".cert.txtpb";
  core::WriteCertificate(out.path, out.cert);
  return out;
}

} // namespace antipode::cli
