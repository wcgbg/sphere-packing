// M9a deep validation, tags = ["manual"]: multi-minute dim-48 constructions.
// Verifies the remaining Cor. 8 baselines (dims 41 D7, 41 S7, 40, 39) in
// P48p from the embedded bases, and spot-realizes the dim-43 complement
// (sqrt(3) D5) in P48q at runtime -- the Cor. 8 chain is not P48p-specific.
#include "antipode/base/exact.h"
#include "antipode/core/antipode.h"
#include "antipode/core/constructions.h"
#include "antipode/core/gram_search.h"
#include "antipode/lattices/p48pq.h"
#include "antipode/lattices/ternary_codes.h"
#include "antipode/linalg/lattice_ops.h"
#include "antipode/linalg/linalg.h"

#include "gtest/gtest.h"

namespace antipode {
namespace {

TEST(Cor8Deep, P48pDims41To39) {
  P48Lattice p48 = BuildP48(PlessSymmetryCode(), "P48p");
  std::vector<Construction> secs = MakeCor8P48Sections(p48);
  ASSERT_EQ(secs.size(), 6u);

  struct Expected {
    int l = 0;
    Rat det_l;
    std::string delta_sqrt;
  };
  // secs[2..5]: dim 41 (D7), dim 41 (S7), dim 40 (S8), dim 39 (S9).
  const std::vector<Expected> exp = {
      {41, Rat(8748), "3^17 / (2^21.5)"},
      {41, Rat(8748), "3^17 / (2^21.5)"},
      {40, Rat(23328), "3^17 / (2^22.5)"},
      {39, Rat(61236), "3^16 / (2^20.5 * 7^0.5)"},
  };
  for (size_t i = 0; i < exp.size(); ++i) {
    const Result r = RunConstruction(secs[i + 2]);
    EXPECT_EQ(r.l, exp[i].l) << "section " << i + 2;
    EXPECT_EQ(r.s, 1) << "section " << i + 2;
    EXPECT_EQ(r.det_l, exp[i].det_l) << "section " << i + 2;
    EXPECT_TRUE(r.det_l_matches)
        << "section " << i + 2 << " (Thm-4 cross-check)";
    EXPECT_EQ(r.delta2.ToStringSqrt(), exp[i].delta_sqrt)
        << "section " << i + 2;
    EXPECT_EQ(r.min_dist2, Rat(6)) << "section " << i + 2;
    EXPECT_TRUE(r.ok) << "section " << i + 2;
  }
}

TEST(Cor8Deep, P48qSpotRealizesD5) {
  P48Lattice p48 = BuildP48(ExtendedQrCode(), "P48q");
  std::vector<IntVec> half =
      EnumerateShortVectors(p48.basis, Int(72), /*one_per_pair=*/true,
                            /*limit=*/100000);
  std::vector<IntVec> pool = half;
  for (const IntVec &v : half) {
    IntVec neg(v.size());
    _fmpz_vec_neg(neg.data(), v.data(), v.size()); // neg = -v
    pool.push_back(std::move(neg));
  }

  const IntMat target = Cor8ComplementGram(5);
  IntMat scaled(target.Rows(), target.Cols());
  fmpz_mat_scalar_mul_fmpz(scaled.raw(), target.raw(),
                           p48.scale.raw()); // scaled = scale * target
  IntMat k_basis =
      FindSectionInPool(pool, scaled, p48.basis, /*max_start=*/200);
  ASSERT_FALSE(k_basis.Empty()) << "sqrt(3)D5 not realized in P48q";

  Factored d43 = Factored::Prime(3, 38); // 3^38 / 2^45
  d43 /= Factored::Prime(2, 45);
  Construction c = MakeSectionConstruction(p48.name + "-cor8-dim43", p48.basis,
                                           p48.scale, Rat(6), k_basis, Rat(972),
                                           d43, /*check_min_norm=*/false);
  const Result r = RunConstruction(c);
  EXPECT_EQ(r.det_l, Rat(972));
  EXPECT_TRUE(r.det_l_matches);
  EXPECT_TRUE(r.ok);
}

} // namespace
} // namespace antipode
