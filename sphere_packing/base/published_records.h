// Best-known center densities from Henry Cohn's sphere-packing tables
// (https://cohn.mit.edu/sphere-packing/), used as the record a new antipode
// construction must beat.
#pragma once

#include "sphere_packing/base/exact.h"

#include <optional>

namespace antipode::base {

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
std::optional<Factored> RecordDelta2(int n);

// Best-known kissing number lower bound in dimension n: the "Lower bound"
// column of https://cohn.mit.edu/kissing-numbers/ (dimensions 1-48 and 72).
// Dimensions with no tabulated record return nullopt, a hard
// error for callers -- same convention as above.
std::optional<long> RecordKissing(int n);

} // namespace antipode::base
