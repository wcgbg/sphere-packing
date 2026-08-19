// Cor. 8 deep validation, tags = ["manual"]: multi-minute dim-48
// constructions. Verifies the remaining Cor. 8 packings (dims 41 D7, 41 S7,
// 40, 39, 38) in P48p, and spot-realizes the dim-43 complement (sqrt(3) D5)
// in P48q at runtime -- the D-part of the Cor. 8 chain is not P48p-specific.
#include "sphere_packing/base/exact.h"
#include "sphere_packing/core/cs82_cor8.h"
#include "sphere_packing/core/packing.h"
#include "sphere_packing/core/realize_section.h"
#include "sphere_packing/core/section_spec.h"
#include "sphere_packing/lattices/p48pq.h"
#include "sphere_packing/lattices/ternary_codes.h"
#include "sphere_packing/linalg/lattice_ops.h"
#include "sphere_packing/linalg/linalg.h"

#include "gtest/gtest.h"

namespace antipode::core {
namespace {

TEST(Cs82Cor8SectionsSlow, P48pDims41To38) {
  lattices::P48Lattice p48 =
      lattices::BuildP48(lattices::PlessSymmetryCode(), "P48p");
  std::vector<PackingSpec> secs = MakeCs82Cor8Sections(p48);
  ASSERT_EQ(secs.size(), 12u);

  struct Expected {
    int l = 0;
    Rat det_l;
    std::string delta_sqrt;
  };
  // secs[7..11]: dim 41 (D7), dim 41 (S7), dim 40 (S8), dim 39 (S9),
  // dim 38 (S10). secs[0..6] (dims 47..42, both dim-45 embeddings) are
  // covered by the non-manual cor8_sections_test.
  const std::vector<Expected> exp = {
      {41, Rat(8748), "3^17 / (2^21.5)"},
      {41, Rat(8748), "3^17 / (2^21.5)"},
      {40, Rat(23328), "3^17 / (2^22.5)"},
      {39, Rat(61236), "3^16 / (2^20.5 * 7^0.5)"},
      {38, Rat(157464), "3^14.5 / (2^20.5)"},
  };
  for (size_t i = 0; i < exp.size(); ++i) {
    const Packing r = BuildPacking(secs[i + 7]);
    EXPECT_EQ(r.l, exp[i].l) << "section " << i + 7;
    EXPECT_EQ(r.s, 1) << "section " << i + 7;
    EXPECT_EQ(r.det_l, exp[i].det_l) << "section " << i + 7;
    EXPECT_TRUE(r.det_l_matches)
        << "section " << i + 7 << " (Thm-4 cross-check)";
    EXPECT_EQ(r.delta2.ToStringSqrt(), exp[i].delta_sqrt)
        << "section " << i + 7;
    EXPECT_EQ(r.min_dist2, Rat(6)) << "section " << i + 7;
    EXPECT_TRUE(r.all_match) << "section " << i + 7;
  }
}

TEST(Cs82Cor8SectionsSlow, P48qSpotRealizesD5) {
  lattices::P48Lattice p48 =
      lattices::BuildP48(lattices::ExtendedQrCode(), "P48q");
  std::vector<IntVec> half =
      linalg::EnumerateShortVectors(p48.basis, Int(72), /*one_per_pair=*/true,
                                    /*limit=*/100000);
  std::vector<IntVec> pool = half;
  for (const IntVec &v : half) {
    IntVec neg(v.size());
    _fmpz_vec_neg(neg.data(), v.data(), v.size()); // neg = -v
    pool.push_back(std::move(neg));
  }

  const IntMat target = Cs82Cor8DnGram(5);
  IntMat scaled(target.Rows(), target.Cols());
  fmpz_mat_scalar_mul_fmpz(scaled.raw(), target.raw(),
                           p48.scale.raw()); // scaled = scale * target
  IntMat k_basis =
      FindSectionInPool(pool, scaled, p48.basis, /*max_start=*/200);
  ASSERT_FALSE(k_basis.Empty()) << "sqrt(3)D5 not realized in P48q";

  Factored d43 = Factored::PrimePower(3, 38); // 3^38 / 2^45
  d43 /= Factored::PrimePower(2, 45);
  PackingSpec c = MakeBareSectionSpec(p48.name + "-cor8-dim43", p48.basis,
                                      p48.scale, Rat(6), k_basis, Rat(972), d43,
                                      /*check_min_norm=*/false);
  const Packing r = BuildPacking(c);
  EXPECT_EQ(r.det_l, Rat(972));
  EXPECT_TRUE(r.det_l_matches);
  EXPECT_TRUE(r.all_match);
}

} // namespace
} // namespace antipode::core
