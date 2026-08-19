// The two published Leech-lattice antipode packings, V20 and V22.
//
// V20 and V22 are the packings' own published names (like P48p), not author
// keys, so they are exempt from the <initials><year> convention the other
// catalogue modules use.
#pragma once

#include "sphere_packing/core/packing.h"

namespace antipode::core {

// Vardy's 20-dimensional packing V20 (Leech, K = sqrt(2) D4).
PackingSpec MakeV20();

// The 22-dimensional packing V22 (Leech, K = sqrt(2) A2).
PackingSpec MakeV22();

} // namespace antipode::core
