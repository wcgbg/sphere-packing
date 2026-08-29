// The certification tail every packing in this repository goes through,
// whatever found it: count contacts against the ambient's complete minimal
// shell, then write a certificate named after its own contents.
//
// The four binaries that produce packings differ only in how they FIND a
// section -- chain_main reads K6, K7, K8 off the order-3 seed in closed form,
// section_extension_main sweeps the minimal shell for K9 and K10,
// section_search_main anneals over k-tuples (the dimension-43 and
// dimension-45 packings), cs82_cor8_main enumerates a fixed list from a 1982
// paper. Past this point they are the same, and each used to carry its own
// copy of it.
//
// This lives in `cli` rather than `core` because it spans both branches of
// the layer graph: BuildPacking and the certificate come from `core`, the
// shell pool and the contact scan from `search`, and core must not depend on
// search.
#pragma once

#include "sphere_packing/base/exact.h"
#include "sphere_packing/core/certificate.h"
#include "sphere_packing/core/packing.h"
#include "sphere_packing/lattices/ambients.h"

#include <optional>
#include <string>
#include <vector>

namespace antipode::cli {

// Every packing's exact kissing number, from ONE sweep of the ambient's
// complete minimal shell (the disk cache in `pool_cache_dir`, built once per
// machine by build_pool_cache_main). Returned in `specs` order.
//
// One sweep for all of them is the point: the shell is 52,416,000 vectors in
// P48, so scanning it per packing would multiply the cost by the batch size.
//
// The two SEARCH binaries do not call this: they already hold a pool resident
// across the search and sweep it directly, so going through here would reload
// the cache. section_extension_main additionally needs the Leech path, where
// the minimal vectors are generated rather than cached. Only the certificate
// write below is common to all four.
std::vector<long> CountKissing(const lattices::Ambient &amb,
                               const std::vector<core::PackingSpec> &specs,
                               const std::string &pool_cache_dir);

// A written certificate and where it went.
struct EmittedCertificate {
  Certificate cert;
  std::string path;
};

// Certificate for one verified packing, written to
// `cert_dir/<basename>.cert.txtpb`.
//
// `basename` empty selects core::CertificateBasename -- the hash of (ambient,
// dim, section basis, cluster), the convention under packings_out/records and
// packings_out/runs, under which two runs that find the same packing produce
// the same file. Pass a name explicitly only for a fixed enumeration from a
// paper, where a human index like "P48p-cor8-A3-dim45" is a coordinate a
// reader can check (packings_out/reproductions).
EmittedCertificate EmitCertificate(const core::PackingSpec &spec,
                                   const core::Packing &packing,
                                   const std::string &ambient_name,
                                   std::optional<long> kissing,
                                   const std::string &cert_dir,
                                   const std::string &basename = "");

} // namespace antipode::cli
