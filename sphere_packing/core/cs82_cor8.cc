#include "sphere_packing/core/cs82_cor8.h"

#include "sphere_packing/core/section_spec.h"
#include "sphere_packing/lattices/ternary_codes.h"
#include "sphere_packing/linalg/linalg.h"

#include "absl/log/check.h"

#include <string>
#include <vector>

namespace antipode::core {

namespace {

// The Cor. 8 coordinate frame. ls71 (Leech-Sloane 1971, reference [26] of
// the 1982 paper) constructs P48p exactly as BuildP48 does -- PackingSpec A
// over the Pless symmetry code plus the section-5.7 density doubling -- so
// the corollary's generators exist verbatim in this repo's coordinates:
// v_{+-i,+-j} = sqrt(3)(e_i +/- e_j) = RootVec pairs (any two coordinates),
// and v* = (-2, 1^14, 0^33) on the support of a weight-15 {0,+-1} codeword w
// of the code ("coordinates for P48p can be chosen so that its minimal
// vectors include ..." -- any such support is an admissible choice of the
// paper's first 15 coordinates, with v* == w mod 3).
//
// w is pinned once and for all: enumerating messages x in F3^24 by integer
// m = sum_i x_i 3^i, the first weight-15 codeword of PlessSymmetryCode() is
// m = 4 (generator rows 0 + 1), negated so +1 entries are the majority. The
// frame window s_0..s_14 lists the +1 coordinates first, so the -2 entry of
// v* sits at s_0 and the D-chains (at most D9, 9 coordinates) stay inside
// the +1 block, matching the sign pattern of the paper's v*.
constexpr int kCs82Cor8Plus[] = {24, 30, 32, 35, 36, 39,
                                 40, 42, 44, 45, 46, 47};
constexpr int kCs82Cor8Minus[] = {0, 1, 25};
constexpr int kCs82Cor8PlusCount = 12;

int Cs82Cor8Coord(int i) {
  return i < kCs82Cor8PlusCount ? kCs82Cor8Plus[i]
                                : kCs82Cor8Minus[i - kCs82Cor8PlusCount];
}

// v* in ambient coordinates (units 1/(2 sqrt 3)): the paper's
// (-2, 1^14, 0^33) with the -2 at s_0 and entries following w's signs.
// v* == w mod 3 with even norm 6, so it lies in the even sublattice of the
// construction-A lattice and hence in P48p; BuildPacking re-checks
// membership and saturation on every run.
IntVec Cs82Cor8VStarVec() {
  IntVec v(lattices::kP48Dim);
  v.Set(Cs82Cor8Coord(0), -4);
  for (int i = 1; i < kCs82Cor8PlusCount; ++i)
    v.Set(kCs82Cor8Plus[i], 2);
  for (int j : kCs82Cor8Minus)
    v.Set(j, -2);
  return v;
}

// Paper-frame generators for the Cor. 8 targets (Laminated Lattices, p. 604):
// integer rows in the frame where P48p's minimal vectors include
// v_{+-i,+-j} = (+-3^2, 0^46) and v* = (-2, 1^14, 0^33), with
// <x,y>_actual = dot(x,y)/3. Rows live in Z^15, the support of v*.
constexpr int kCs82Cor8FrameDim = 15;

// sqrt(3) A_m on the first m+1 frame coordinates: the chain
// {e_0 - e_1, ..., e_{m-1} - e_m} scaled by 3 (the zero-coordinate-sum part
// of D_{m+1}, per the Cor. 8 proof).
std::vector<IntVec> Sqrt3ARows(int m) {
  CHECK_GE(m, 1);
  CHECK_LE(m + 1, kCs82Cor8FrameDim);
  std::vector<IntVec> rows;
  for (int i = 0; i < m; ++i) {
    IntVec v(kCs82Cor8FrameDim);
    v.Set(i, 3);
    v.Set(i + 1, -3);
    rows.push_back(std::move(v));
  }
  return rows;
}

// sqrt(3) D_m on the first m frame coordinates: the standard root basis
// {e_0 - e_1, ..., e_{m-2} - e_{m-1}, e_{m-2} + e_{m-1}} scaled by 3.
std::vector<IntVec> Sqrt3DRows(int m) {
  CHECK_GE(m, 2);
  CHECK_LE(m, kCs82Cor8FrameDim);
  std::vector<IntVec> rows;
  for (int i = 0; i + 1 < m; ++i) {
    IntVec v(kCs82Cor8FrameDim);
    v.Set(i, 3);
    v.Set(i + 1, -3);
    rows.push_back(std::move(v));
  }
  IntVec v(kCs82Cor8FrameDim);
  v.Set(m - 2, 3);
  v.Set(m - 1, 3);
  rows.push_back(std::move(v));
  return rows;
}

IntVec Cs82Cor8VStar() {
  IntVec v(kCs82Cor8FrameDim);
  v.Set(0, -2);
  for (int i = 1; i < kCs82Cor8FrameDim; ++i)
    v.Set(i, 1);
  return v;
}

// E-series simple roots (Bourbaki numbering: the chain a1-a3-a4-...-a8 with
// a2 attached to a4), stored as 6*root in Z^8 so that sqrt(3)-scaled inner
// products are dot/12: <sqrt(3)a, sqrt(3)b> = 3<a,b> = dot(6a, 6b)/12.
std::vector<IntVec> Sqrt3ERows(int m) {
  CHECK_GE(m, 6);
  CHECK_LE(m, 8);
  auto row = [](std::initializer_list<long> vals) {
    IntVec v(8);
    long i = 0;
    for (long x : vals)
      v.Set(i++, x);
    return v;
  };
  std::vector<IntVec> rows = {
      row({3, -3, -3, -3, -3, -3, -3, 3}), // a1 = (e1+e8-e2-...-e7)/2
      row({6, 6, 0, 0, 0, 0, 0, 0}),       // a2 = e1+e2
      row({-6, 6, 0, 0, 0, 0, 0, 0}),      // a3 = e2-e1
      row({0, -6, 6, 0, 0, 0, 0, 0}),      // a4 = e3-e2
      row({0, 0, -6, 6, 0, 0, 0, 0}),      // a5 = e4-e3
      row({0, 0, 0, -6, 6, 0, 0, 0}),      // a6 = e5-e4
      row({0, 0, 0, 0, -6, 6, 0, 0}),      // a7 = e6-e5
      row({0, 0, 0, 0, 0, -6, 6, 0}),      // a8 = e7-e6
  };
  rows.resize(m);
  return rows;
}

} // namespace

IntMat Cs82Cor8AnBasis(int k) {
  CHECK(1 <= k && k <= 14) << "Cs82Cor8AnBasis: k must be 1..14, "
                              "got "
                           << k;
  std::vector<IntVec> rows;
  for (int i = 0; i < k; ++i)
    rows.push_back(
        lattices::P48RootVector(Cs82Cor8Coord(i), Cs82Cor8Coord(i + 1), -1));
  return IntMat::FromRows(rows);
}

IntMat Cs82Cor8DnBasis(int k) {
  CHECK(2 <= k && k <= 15) << "Cs82Cor8DnBasis: k must be 2..15, "
                              "got "
                           << k;
  std::vector<IntVec> rows;
  for (int i = 0; i + 1 < k; ++i)
    rows.push_back(
        lattices::P48RootVector(Cs82Cor8Coord(i), Cs82Cor8Coord(i + 1), -1));
  rows.push_back(
      lattices::P48RootVector(Cs82Cor8Coord(k - 2), Cs82Cor8Coord(k - 1), 1));
  return IntMat::FromRows(rows);
}

IntMat Cs82Cor8SnBasis(int k) {
  // The D_{k-1} chain must stay inside the codeword's constant-sign +block
  // (12 coordinates) for the v* inner products to match SnGram, capping k at
  // 13 even though the S_k Gram itself extends to 16.
  CHECK(3 <= k && k <= 13) << "Cs82Cor8SnBasis: k must be 3..13, "
                              "got "
                           << k;
  std::vector<IntVec> rows;
  for (int i = 0; i + 2 < k; ++i)
    rows.push_back(
        lattices::P48RootVector(Cs82Cor8Coord(i), Cs82Cor8Coord(i + 1), -1));
  rows.push_back(
      lattices::P48RootVector(Cs82Cor8Coord(k - 3), Cs82Cor8Coord(k - 2), 1));
  rows.push_back(Cs82Cor8VStarVec());
  return IntMat::FromRows(rows);
}

IntMat Cs82Cor8AnGram(int k) {
  return linalg::ActualGram(IntMat::FromRows(Sqrt3ARows(k)), Int(3));
}

IntMat Cs82Cor8DnGram(int k) {
  return linalg::ActualGram(IntMat::FromRows(Sqrt3DRows(k)), Int(3));
}

IntMat Cs82Cor8SnGram(int k) {
  // S_k = <sqrt(3) D_{k-1}, v*>: the glue vector v* sticks out of the first
  // k-1 coordinates, so the span is k-dimensional (Cor. 8 proof).
  std::vector<IntVec> rows = Sqrt3DRows(k - 1);
  rows.push_back(Cs82Cor8VStar());
  return linalg::ActualGram(IntMat::FromRows(rows), Int(3));
}

std::vector<PackingSpec> MakeCs82Cor8Sections(const lattices::P48Lattice &p48) {
  // The full Cor. 8 chain (n = 1..10, both n = 7 classes), constructed
  // directly in the ls71 frame above -- no search realization. Each basis
  // Gram is re-checked against its computed Cor. 8 target and everything
  // again by BuildPacking. Complements: sqrt(3)A1, A2, A3, sqrt(3)D4..D7,
  // S7, S8, S9, S10 -- packing dims 47..38.
  CHECK_EQ(p48.name, "P48p") << "the Cor. 8 v* frame is Pless-code-specific";

  // delta^2 literals: (3/2)^(48-k) / det, the Cor. 8 values (pinned
  // independently of prev_results by cor8_targets_test).
  Factored d47 = Factored::PrimePower(3, 46); // 3^46 / 2^48
  d47 /= Factored::PrimePower(2, 48);
  Factored d46 = Factored::PrimePower(3, 43); // 3^43 / 2^46
  d46 /= Factored::PrimePower(2, 46);
  Factored d45 = Factored::PrimePower(3, 42); // 3^42 / 2^47
  d45 /= Factored::PrimePower(2, 47);
  Factored d44 = Factored::PrimePower(3, 40); // 3^40 / 2^46
  d44 /= Factored::PrimePower(2, 46);
  Factored d43 = Factored::PrimePower(3, 38); // 3^38 / 2^45
  d43 /= Factored::PrimePower(2, 45);
  Factored d42 = Factored::PrimePower(3, 36); // 3^36 / 2^44
  d42 /= Factored::PrimePower(2, 44);
  Factored d41 = Factored::PrimePower(3, 34); // 3^34 / 2^43
  d41 /= Factored::PrimePower(2, 43);
  Factored d40 = Factored::PrimePower(3, 34); // 3^34 / 2^45
  d40 /= Factored::PrimePower(2, 45);
  Factored d39 = Factored::PrimePower(3, 32); // 3^32 / (2^41 * 7)
  d39 /= Factored::PrimePower(2, 41);
  d39 /= Factored::PrimePower(7, 1);
  Factored d38 = Factored::PrimePower(3, 29); // 3^29 / 2^41
  d38 /= Factored::PrimePower(2, 41);

  auto make = [&p48](const std::string &name, const IntMat &kb,
                     const IntMat &target, const Factored &delta2) {
    CHECK(linalg::Gram(kb) == linalg::ScaleGram(target, p48.scale))
        << name << ": k-basis has the wrong Gram matrix";
    return MakeBareSectionSpec(name, p48.basis, p48.scale, Rat(6), kb,
                               Rat(linalg::Det(target)), delta2,
                               /*check_min_norm=*/false);
  };
  return {
      make(p48.name + "-cor8-A1-dim47", Cs82Cor8AnBasis(1), Cs82Cor8AnGram(1),
           d47),
      make(p48.name + "-cor8-A2-dim46", Cs82Cor8AnBasis(2), Cs82Cor8AnGram(2),
           d46),
      make(p48.name + "-cor8-A3-dim45", Cs82Cor8AnBasis(3), Cs82Cor8AnGram(3),
           d45),
      make(p48.name + "-cor8-D3-dim45", Cs82Cor8DnBasis(3), Cs82Cor8DnGram(3),
           d45),
      make(p48.name + "-cor8-D4-dim44", Cs82Cor8DnBasis(4), Cs82Cor8DnGram(4),
           d44),
      make(p48.name + "-cor8-D5-dim43", Cs82Cor8DnBasis(5), Cs82Cor8DnGram(5),
           d43),
      make(p48.name + "-cor8-D6-dim42", Cs82Cor8DnBasis(6), Cs82Cor8DnGram(6),
           d42),
      make(p48.name + "-cor8-D7-dim41", Cs82Cor8DnBasis(7), Cs82Cor8DnGram(7),
           d41),
      make(p48.name + "-cor8-S7-dim41", Cs82Cor8SnBasis(7), Cs82Cor8SnGram(7),
           d41),
      make(p48.name + "-cor8-S8-dim40", Cs82Cor8SnBasis(8), Cs82Cor8SnGram(8),
           d40),
      make(p48.name + "-cor8-S9-dim39", Cs82Cor8SnBasis(9), Cs82Cor8SnGram(9),
           d39),
      make(p48.name + "-cor8-S10-dim38", Cs82Cor8SnBasis(10),
           Cs82Cor8SnGram(10), d38),
  };
}

namespace {

// m times the E_k Cartan Gram (k = 6, 7, 8), i.e. sqrt(m)E_k with minimal
// norm 2m. Only FloorTargetGram (m = 3) uses it; it was public for a Leech
// realization harness (m = 2) that no longer exists.
IntMat EnScaledGram(int k, long m) {
  CHECK(6 <= k && k <= 8) << "EnScaledGram: k must be 6..8, got " << k;
  // Sqrt3ERows stores 6*root, so dot/36 is the Cartan Gram; scale it by m.
  IntMat cartan = linalg::ActualGram(IntMat::FromRows(Sqrt3ERows(k)), Int(36));
  IntMat g(k, k);
  fmpz_mat_scalar_mul_si(g.raw(), cartan.raw(), m); // g = m * cartan
  return g;
}

} // namespace

IntMat FloorTargetGram(int k) { return EnScaledGram(k, 3); }

} // namespace antipode::core
