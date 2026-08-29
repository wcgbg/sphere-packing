// Best-known center densities and kissing numbers: Henry Cohn's tables
// (https://cohn.mit.edu/sphere-packing/,
// https://cohn.mit.edu/kissing-numbers/). The record a new antipode
// construction must beat.
//
// The DENSITY table carries no override from this repository: it is Cohn's
// table, so every packing this project certifies in dims 38-43 reads as
// "beats".
//
// The KISSING table does carry overrides, in dims 42-47 only: the exact counts
// of the Conway-Sloane 1982 Cor. 8 cross-sections (reproductions/cs82cor8),
// computed here and larger than the tabulated lower bounds.

#pragma once

#include "sphere_packing/base/exact.h"

#include <optional>

namespace antipode::base {

// Best-known center density squared in dimension n, returned in
// fully-factored form -- the same convention as Packing::delta2 and the
// paper's expected_delta2.
//
// The center density delta is recovered as the square root:
//
//   r->ToStringSqrt()            // e.g. "1 / (2 * 3^0.5)"
//   std::sqrt(r->ToDouble())     // numeric value
//
// Values are the "Center density" column of Cohn's table up to dimension 48.
// Dimensions with no tabulated delta^2 record return nullopt.
std::optional<Factored> RecordDelta2(int n);

// Best-known kissing number lower bound in dimension n: the "Lower bound"
// column of https://cohn.mit.edu/kissing-numbers/ (dimensions 1-48 and 72),
// with Conway-Sloane 1982 Cor. 8 in dims 42-47 (in dims 40 and 41 those
// sections fall below the tabulated bound). Dimensions with no
// tabulated kissing record return nullopt, a hard error for callers -- same
// convention as above.
std::optional<long> RecordKissing(int n);

} // namespace antipode::base
