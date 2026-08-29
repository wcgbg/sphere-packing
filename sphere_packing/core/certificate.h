// Self-contained, re-verifiable certificates for antipode packings.
//
// Certificate is the generated proto message (certificate.proto): it carries
// everything needed to rebuild and exactly re-verify a packing from scratch.
// Exact rationals travel as canonical "p/q" strings and matrices as
// space-separated decimal row strings; this header's helpers convert them to
// Rat/IntMat at the boundary. Files are text protos (*.cert.txtpb). No
// search result is real until verify_main accepts its certificate.
#pragma once

#include "sphere_packing/base/exact.h"
#include "sphere_packing/core/certificate.pb.h"
#include "sphere_packing/core/packing.h"

#include <cstdint>
#include <optional>
#include <string>

namespace antipode::core {

// IntMat <-> Certificate::Matrix (space-separated decimal row strings).
// MatFromProto CHECKs that every row has exactly cols() entries.
Certificate::Matrix MatToProto(const IntMat &m);
IntMat MatFromProto(const Certificate::Matrix &m);

// Builds a certificate from a verified construction. The cluster coordinates
// are y_ij = <u_i, k_j>_actual, exact integers for u_i in M = K*. The delta^2
// record relation is computed against published_records. When `packing_kissing`
// is set (the packing kissing number, max per-sphere contacts over all
// translates -- see search/contacts.h) the kissing claim fields are filled
// against RecordKissing, which must be tabulated for the dimension.
Certificate MakeCertificate(const PackingSpec &c, const Packing &r,
                            const std::string &ambient,
                            std::optional<long> packing_kissing = std::nullopt);

// The certificate's filename stem, derived from its own contents.
//
// A certificate's name must be stable: two runs that find the same packing
// must produce the same name, and adopting a find into published_records must
// not rot it. The old scheme was "<ambient>-<how>-dim<N>-<index>", where
// <index> was the find's rank in one run's top list -- pure search
// bookkeeping, which shifted between runs and had already forced one
// re-anchoring of the paper.
//
// So the stem is <ambient>-<hash>, where <hash> is an FNV-1a digest of the
// four fields that identify the packing: ambient, dim, the section basis and
// the cluster. Deliberately NOT delta2_record or the kissing fields -- those
// are point-in-time claims, and a name that moved when the record table moved
// would defeat the purpose.
std::string CertificateBasename(const Certificate &cert);

void WriteCertificate(const std::string &path, const Certificate &cert);

// Parses a certificate file; nullopt on malformed input (text-proto parse
// failure, missing matrices, malformed numerals, or a delta2_record whose
// presence disagrees with delta2_record_relation's).
std::optional<Certificate> ReadCertificate(const std::string &path);

// Rebuilds the PackingSpec a certificate describes: the named ambient
// (built from source via GetAmbient) and S reconstructed from the cluster's
// integer dual coordinates. Callers run it through BuildPacking to
// re-verify and to obtain the packing data (l_basis, translates) -- this is
// how VerifyCertificate and the contact scanner both start.
PackingSpec SpecFromCertificate(const Certificate &cert);

// Rebuilds the named ambient from scratch, reconstructs S from the dual
// coordinates, re-runs the full construction verification (saturation,
// S subset M, det L, exact delta^2 -- all the BuildPacking checks) and
// re-derives both record relations against the certificate's OWN delta2_record
// and kissing_record (point-in-time; drift against today's published_records is
// only logged). Returns true iff every check passes; mismatches are logged.
// Structural violations (e.g. a non-saturated section) CHECK-fail inside
// BuildPacking.
bool VerifyCertificate(const Certificate &cert);

} // namespace antipode::core
