// Self-contained, re-verifiable certificates for antipode packings.
//
// Certificate is the generated proto message (certificate.proto): it carries
// everything needed to rebuild and exactly re-verify a packing from scratch.
// Exact rationals travel as canonical "p/q" strings and matrices as
// space-separated decimal row strings; this header's helpers convert them to
// Rat/IntMat at the boundary. Files are text protos (*.cert.txtpb). No
// search result is real until verify_main accepts its certificate.
#pragma once

#include "antipode/base/exact.h"
#include "antipode/core/antipode.h"
#include "antipode/core/certificate.pb.h"

#include <cstdint>
#include <optional>
#include <string>

namespace antipode {

// FNV-1a hash of the scaled Gram matrix of an ambient basis.
uint64_t AmbientGramHash(const IntMat &basis);

// IntMat <-> Certificate::Matrix (space-separated decimal row strings).
// MatFromProto CHECKs that every row has exactly cols() entries.
Certificate::Matrix MatToProto(const IntMat &m);
IntMat MatFromProto(const Certificate::Matrix &m);

// Builds a certificate from a verified construction. The cluster coordinates
// are y_ij = <u_i, k_j>_actual, exact integers for u_i in M = K*. The record
// relation is computed against prev_results.
Certificate MakeCertificate(const Construction &c, const Result &r,
                            const std::string &ambient);

void WriteCertificate(const std::string &path, const Certificate &cert);

// Parses a certificate file; nullopt on malformed input (text-proto parse
// failure, missing matrices, malformed numerals, or a record_delta2 whose
// presence disagrees with record_relation's).
std::optional<Certificate> ReadCertificate(const std::string &path);

// Rebuilds the Construction a certificate describes: the named ambient
// (built from source via GetAmbient) and S reconstructed from the cluster's
// integer dual coordinates. Callers run it through RunConstruction to
// re-verify and to obtain the packing data (l_basis, translates) -- this is
// how VerifyCertificate and the contact scanner both start.
Construction ConstructionFromCertificate(const Certificate &cert);

// Rebuilds the named ambient from scratch, reconstructs S from the dual
// coordinates, re-runs the full construction verification (saturation,
// S subset M, det L, exact delta^2 -- all the RunConstruction checks) and
// re-derives the record relation from prev_results. Returns true iff every
// check passes; mismatches are logged. Structural violations (e.g. a
// non-saturated section) CHECK-fail inside RunConstruction.
bool VerifyCertificate(const Certificate &cert);

} // namespace antipode
