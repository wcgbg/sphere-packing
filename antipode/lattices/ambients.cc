#include "antipode/lattices/ambients.h"

#include "antipode/lattices/leech.h"
#include "antipode/lattices/p48nm.h"
#include "antipode/lattices/p48pq.h"
#include "antipode/lattices/ternary_codes.h"

#include "absl/log/check.h"
#include "absl/log/log.h"

namespace antipode {

AmbientParams GetAmbientParams(const std::string &name) {
  if (name == "Leech")
    return {24, Rat(4)};
  if (name == "P48p" || name == "P48q" || name == "P48n" || name == "P48m")
    return {48, Rat(6)};
  LOG(FATAL) << "unknown ambient: " << name;
}

namespace {

// The built ambient must agree with the table GetAmbientParams serves from
// memory, or a search could be bounded for the wrong lattice.
const Ambient &Checked(const Ambient &a) {
  const AmbientParams p = GetAmbientParams(a.name);
  CHECK_EQ(a.basis->Rows(), static_cast<long>(p.n)) << a.name;
  CHECK(a.mu == p.mu) << a.name;
  return a;
}

} // namespace

const Ambient &GetAmbient(const std::string &name) {
  if (name == "Leech") {
    static const Ambient a{"Leech",
                           &LeechBasis(),
                           Int(8),
                           Rat(4),
                           /*check_min_norm=*/true,
                           /*kissing=*/196560};
    return Checked(a);
  }
  if (name == "P48p") {
    static const P48Lattice p48p(BuildP48(PlessSymmetryCode(), "P48p"));
    static const Ambient a{"P48p",
                           &p48p.basis,
                           p48p.scale,
                           Rat(6),
                           /*check_min_norm=*/false,
                           /*kissing=*/52416000};
    return Checked(a);
  }
  if (name == "P48q") {
    static const P48Lattice p48q(BuildP48(ExtendedQrCode(), "P48q"));
    static const Ambient a{"P48q",
                           &p48q.basis,
                           p48q.scale,
                           Rat(6),
                           /*check_min_norm=*/false,
                           /*kissing=*/52416000};
    return Checked(a);
  }
  // P48n / P48m (plan M5b): minimal norm 6 rests on the catalogue plus the
  // BKZ-40 probe in p48nm_probe_test -- there is no ternary-code construction
  // proof, so RunConstruction must not attempt the dim-48 empty-ball check.
  if (name == "P48n") {
    static const Extremal48 p48n(BuildP48n());
    static const Ambient a{"P48n",
                           &p48n.basis,
                           p48n.scale,
                           Rat(6),
                           /*check_min_norm=*/false,
                           /*kissing=*/52416000};
    return Checked(a);
  }
  if (name == "P48m") {
    static const Extremal48 p48m(BuildP48m());
    static const Ambient a{"P48m",
                           &p48m.basis,
                           p48m.scale,
                           Rat(6),
                           /*check_min_norm=*/false,
                           /*kissing=*/52416000};
    return Checked(a);
  }
  LOG(FATAL) << "unknown ambient: " << name;
}

} // namespace antipode
