// Named ambient lattices, constructed once per process and cached. Search
// binaries and the certificate verifier resolve ambients through this module
// so the expensive constructions (P48 needs minutes of BKZ) never run twice.
#pragma once

#include "antipode/base/exact.h"

#include <string>

namespace antipode {

struct Ambient {
  std::string name;    // "Leech", "P48p", "P48q"
  const IntMat *basis = nullptr; // ambient scaled integer coordinates
  Int scale;           // <x,y>_actual = Dot(x,y) / scale
  Rat mu;              // minimal norm (actual)
  // Whether RunConstruction must re-verify the minimal norm. False for P48:
  // BuildP48 already establishes it (and the empty-ball check in dim 48 is
  // prohibitively slow).
  bool check_min_norm = true;
  // Number of minimal vectors, when known exactly (0 = unknown): 196560 for
  // Leech; 52,416,000 for every extremal even unimodular 48-dim lattice (the
  // theta series is unique, SPLAG Ch. 7). Used as an exact cross-check when a
  // search pool enumerates the complete minimal shell.
  long kissing = 0;
};

// Returns the ambient by name, building and caching it on first use.
// CHECK-fails on an unknown name.
const Ambient &GetAmbient(const std::string &name);

// The ambient's dimension and minimal norm, WITHOUT building it (P48 costs
// minutes of BKZ). A search whose verdict depends only on (n, mu) -- e.g. the
// k = 2 Gram sweep, which rules out cells for every unimodular lattice with
// these parameters at once -- should ask here and build only to realize a find.
struct AmbientParams {
  int n = 0;
  Rat mu;
};
AmbientParams GetAmbientParams(const std::string &name);

} // namespace antipode
