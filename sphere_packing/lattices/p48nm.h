// The two remaining known extremal even unimodular 48-dimensional lattices
// (plan M5b): P48n (Nebe's cyclo-quaternionic lattice; Nebe--Sloane catalogue
// entry CQ48a, NAME "P_48n") and P48m (Nebe, arXiv:1312.3780, "A fourth
// extremal even unimodular lattice of dimension 48"; catalogue entry P48m).
// Both have det 1, minimal norm 6 and kissing number 52,416,000 (the extremal
// theta series is unique in dim 48).
//
// The catalogue provides only Gram matrices -- no coordinates, and unlike
// P48p/P48q no ternary-code construction. To fit the repo's
// scaled-integer-coordinate convention (<x,y>_actual = Dot(x,y)/scale), each
// lattice is coordinatized through an orthogonal frame found once, offline
// (by a one-off harvester binary): 48 pairwise orthogonal
// lattice vectors f_j of norm 6 t_j^2, as coefficient rows F w.r.t. the
// catalogue basis, F G F^T = diag(6 t_j^2). With c = lcm(t_j), the integer
// matrix
//
//   B[:,j] = (c / t_j) * (G F^T)[:,j]   satisfies   B B^T = 6 c^2 * G
//
// exactly, i.e. B is a basis in units 1/sqrt(6 c^2), row i of B being the
// coordinates of the i-th catalogue basis vector. The identity
// B B^T = scale * G is re-verified exactly on every build, so the offline
// harvest is never trusted.
//
// Minimal norm 6 rests on the catalogue/literature plus the BKZ-40
// short-vector probe in p48nm_probe_test (manual target), mirroring the
// P48p/P48q and Gamma72 trust models; certificates over these ambients carry
// that provenance.
#pragma once

#include "sphere_packing/base/exact.h"

#include <string>

namespace antipode::lattices {

// The verbatim catalogue Gram matrices (actual, unscaled: diagonals 6 and 8,
// det 1, even). Built and CHECK-verified (symmetry, even diagonal,
// determinant 1) once per process.
const IntMat &P48nCatalogueGram();
const IntMat &P48mCatalogueGram();

struct Extremal48 {
  std::string name; // "P48n" or "P48m"
  IntMat basis;     // 48 x 48, scaled integer coordinates
  Int scale;        // <x,y>_actual = Dot(x,y) / scale
};

// Verify exactly, on every call: Gram(basis) == scale * catalogue Gram --
// which pins evenness, det 1, and isometry with the catalogue lattice -- plus
// a norm-6 witness row.
Extremal48 BuildP48n();
Extremal48 BuildP48m();

// An order-3 automorphism of P48n whose fixed lattice is sqrt(3)(E8 + E8),
// the P48n counterpart of the Pless / QR code automorphisms behind the
// Dorofeev sections (core/chain_sections). It is the product g2 g3 g4
// of the catalogue's GROUP_GENERATORS of entry CQ48a (0-based), acting on
// coefficient rows w.r.t. the catalogue basis -- i.e. on the rows of
// BuildP48n().basis -- as c -> c * h. CHECK-verified once per process:
// h G h^T = G for the catalogue Gram, h^3 = I, and a 16-dimensional fixed
// space. (P48m's order-3 automorphisms are fixed-point free: no analogue.)
const IntMat &P48nOrder3Automorphism();

} // namespace antipode::lattices
