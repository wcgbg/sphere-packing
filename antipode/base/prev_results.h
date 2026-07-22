// Best-known center densities from Henry Cohn's sphere-packing tables
// (https://cohn.mit.edu/sphere-packing/), used as the record a new antipode
// construction must beat.
#pragma once

#include "antipode/base/exact.h"

#include <optional>

namespace antipode {

// Best-known center density squared in dimension n, returned in
// fully-factored form -- the same convention as Result::delta2 and the
// paper's expected_delta2.
//
// The center density delta is recovered as the square root:
//
//   r->ToStringSqrt()            // e.g. "1 / (2 * 3^0.5)"
//   std::sqrt(r->ToDouble())     // numeric value
//
// Values are the "Center density" column of Cohn's table up to dimension 48.
// Dimensions with no tabulated record return nullopt.
std::optional<Factored> CenterDensitySqrPrevLowerBound(int n);

} // namespace antipode
