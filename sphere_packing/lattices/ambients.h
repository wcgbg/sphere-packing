// Named ambient lattices, constructed once per process and cached. Search
// binaries and the certificate verifier resolve ambients through this module
// so the expensive constructions (P48 needs minutes of BKZ) never run twice.
#pragma once

#include "sphere_packing/base/exact.h"

#include <cstdint>
#include <string>

namespace antipode::lattices {

struct Ambient {
  std::string name;              // "Leech", "P48p", "P48q"
  const IntMat *basis = nullptr; // ambient scaled integer coordinates
  Int scale;                     // <x,y>_actual = Dot(x,y) / scale
  Rat mu;                        // minimal norm (actual)
  // Whether BuildPacking must re-verify the minimal norm. False for P48:
  // BuildP48 already establishes it (and the empty-ball check in dim 48 is
  // prohibitively slow).
  bool check_min_norm = true;
  // Number of minimal vectors, when known exactly (0 = unknown): 196560 for
  // Leech; 52,416,000 for every extremal even unimodular 48-dim lattice (the
  // theta series is unique, SPLAG Ch. 7). Used as an exact cross-check when a
  // search pool enumerates the complete minimal shell.
  long num_minimal_vectors = -1;
};

// Returns the ambient by name, building and caching it on first use.
// CHECK-fails on an unknown name.
const Ambient &GetAmbient(const std::string &name);

// FNV-1a hash of the scaled Gram matrix of an ambient basis: the ambient's
// identity, as recorded in every certificate's ambient_gram_hash field and
// re-checked by VerifyCertificate against the freshly rebuilt lattice.
//
// The exact byte sequence hashed is load-bearing. Any change here -- a
// different formatter, hashing the raw limbs, dropping the trailing comma,
// column-major order -- changes every value and invalidates every checked-in
// certificate. lattices:ambients_p48_test pins the four P48 values.
uint64_t AmbientGramHash(const IntMat &basis);

// The ambient's minimal norm in its scaled integer units, mu * scale -- the
// radius the minimal-shell enumerators and pool caches are keyed on.
// CHECK-fails unless the product is an exact integer, rather than silently
// dropping a denominator the way (a.mu * a.scale).get_num() would.
Int ScaledMinNorm(const Ambient &a);

// The ambient's dimension and minimal norm, WITHOUT building it (P48 costs
// minutes of BKZ). A search whose verdict depends only on (n, mu) -- e.g. the
// k = 2 Gram sweep, which rules out cells for every unimodular lattice with
// these parameters at once -- should ask here and build only to realize a find.
struct AmbientParams {
  int n = 0;
  Rat mu;
};
AmbientParams GetAmbientParams(const std::string &name);

} // namespace antipode::lattices
