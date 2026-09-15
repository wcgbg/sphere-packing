#include "sphere_packing/core/chain_sections.h"

#include "sphere_packing/core/realize_section.h"
#include "sphere_packing/core/section_spec.h"
#include "sphere_packing/lattices/p48nm.h"
#include "sphere_packing/lattices/ternary_codes.h"
#include "sphere_packing/linalg/lattice_ops.h"
#include "sphere_packing/linalg/linalg.h"

#include "absl/log/check.h"
#include "absl/log/log.h"

#include <numeric>
#include <string>
#include <vector>

namespace antipode::core {
namespace {

constexpr int kFixedRank = 16;
constexpr long kRootCount = 480; // |roots(E8 + E8)|
constexpr long kE8RootCount = 240;

// Union-find root with path halving.
int Find(std::vector<int> &parent, int x) {
  while (parent[x] != x) {
    parent[x] = parent[parent[x]];
    x = parent[x];
  }
  return x;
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

// The chain's determinants, indexed by rank - 6. Theorem 4 of the paper.
constexpr long kChainDets[] = {2187, 4374, 6561, 21870, 54675};

} // namespace

IntMat EnScaledGram(int k, long m) {
  CHECK(6 <= k && k <= 8) << "EnScaledGram: k must be 6..8, got " << k;
  // Sqrt3ERows stores 6*root, so dot/36 is the Cartan Gram; scale it by m.
  IntMat cartan = linalg::ActualGram(IntMat::FromRows(Sqrt3ERows(k)), Int(36));
  IntMat g(k, k);
  fmpz_mat_scalar_mul_si(g.raw(), cartan.raw(), m); // g = m * cartan
  return g;
}

IntMat FloorTargetGram(int k) { return EnScaledGram(k, 3); }

IntMat SeedFixedLattice(const lattices::P48Lattice &p48) {
  IntMat fixed;
  if (p48.name == "P48p" || p48.name == "P48q") {
    // A signed coordinate permutation (the code's Moebius element).
    const IntMat sigma = lattices::MonomialMatrix(
        p48.name == "P48p" ? lattices::PlessOrder3Automorphism()
                           : lattices::QrOrder3Automorphism());
    fixed = linalg::FixedSublattice(p48.basis, sigma);
  } else if (p48.name == "P48n") {
    // The catalogue automorphism, given on coefficient rows of the basis.
    fixed = linalg::FixedSublatticeOfCoefficientMap(
        p48.basis, lattices::P48nOrder3Automorphism());
  } else {
    LOG(FATAL) << "no order-3 automorphism with fixed lattice sqrt(3)(E8+E8) "
                  "is known for "
               << p48.name
               << " (P48m's order-3 automorphisms are fixed-point free)";
  }
  IntMat f = linalg::LLLReduce(fixed);
  CHECK_EQ(f.Rows(), kFixedRank) << "fixed lattice of sigma is not rank 16";
  // F / sqrt(3) must be even unimodular: actual Gram divisible by 3 with
  // even (actual / 3) diagonal, and det(actual) = 3^16.
  const IntMat g = linalg::ActualGram(f, p48.scale);
  for (long i = 0; i < kFixedRank; ++i)
    for (long j = 0; j < kFixedRank; ++j) {
      CHECK(g(i, j) % 3 == 0) << "fixed lattice Gram not divisible by 3";
      if (i == j)
        CHECK((g(i, i) / 3) % 2 == 0) << "F / sqrt(3) is not even";
    }
  CHECK_EQ(linalg::Det(g), IPow(Int(3), kFixedRank))
      << "det of the fixed lattice is not 3^16";
  return f;
}

SeedRoots SeedE8E8Roots(const IntMat &fixed, const Int &scale) {
  CHECK_EQ(fixed.Rows(), kFixedRank);
  const long n = fixed.Cols();
  const Int min_scaled = Int(6) * scale; // norm 6 in the ambient's units
  // Coefficient vectors of the norm-6 vectors of F, both signs. The count
  // below is a completeness claim (all 480 roots), so use the certified
  // exact enumeration; `fixed` is already LLL-reduced.
  const std::vector<IntVec> coeffs =
      linalg::EnumerateGramVectorsExact(linalg::Gram(fixed), min_scaled);
  CHECK_EQ(static_cast<long>(coeffs.size()), kRootCount)
      << "expected 480 minimal vectors in sqrt(3)(E8 + E8)";
  IntMat roots(kRootCount, n);
  fmpz_mat_mul(roots.raw(), IntMat::FromRows(coeffs).raw(),
               fixed.raw()); // roots = coeffs * fixed (to ambient)
  for (long i = 0; i < kRootCount; ++i)
    CHECK_EQ(Norm2(roots.RowVec(i)), min_scaled) << "root of norm != 6";
  // Split by orthogonality: roots in different E8 factors are orthogonal,
  // roots in the same factor are connected through nonzero inner products.
  std::vector<int> parent(kRootCount);
  std::iota(parent.begin(), parent.end(), 0);
  for (long i = 0; i < kRootCount; ++i)
    for (long j = i + 1; j < kRootCount; ++j)
      // dot = <root_i, root_j> (scaled)
      if (!fmpz_is_zero(base::Dot(roots.RowPtr(i), roots.RowPtr(j), n).raw()))
        parent[Find(parent, i)] = Find(parent, j);
  const int ra = Find(parent, 0);
  SeedRoots out;
  int other = -1;
  for (long i = 0; i < kRootCount; ++i) {
    const int r = Find(parent, i);
    if (r == ra) {
      out.a.push_back(roots.RowVec(i));
    } else {
      if (other < 0)
        other = r;
      CHECK_EQ(r, other) << "roots split into more than two components";
      out.b.push_back(roots.RowVec(i));
    }
  }
  CHECK_EQ(static_cast<long>(out.a.size()), kE8RootCount)
      << "expected sqrt(3)(E8 + E8): a single component of 480 roots would be "
         "sqrt(3)D16+ (the fixed lattice in P48p's min-4 neighbour)";
  CHECK_EQ(static_cast<long>(out.b.size()), kE8RootCount);
  return out;
}

ChainSeed BuildChainSeed(const lattices::P48Lattice &p48) {
  ChainSeed seed;
  seed.fixed = SeedFixedLattice(p48);
  seed.roots = SeedE8E8Roots(seed.fixed, p48.scale);
  // The Weyl group of E8 is transitive on roots, so the first root is as good
  // a first simple root as any: max_start = 1.
  const IntMat target = linalg::ScaleGram(FloorTargetGram(8), p48.scale);
  seed.e8_basis =
      FindSectionInPool(seed.roots.a, target, p48.basis, /*max_start=*/1);
  CHECK(!seed.e8_basis.Empty())
      << "no 3*Cartan(E8) basis among the 240 roots of the first component";
  CHECK(linalg::Gram(seed.e8_basis) == target);
  return seed;
}

Int ChainDet(int k) {
  CHECK(6 <= k && k <= 10) << "ChainDet: k must be 6..10, got " << k;
  return Int(kChainDets[k - 6]);
}

IntMat ChainGram(int k) {
  CHECK(6 <= k && k <= 8)
      << "ChainGram: only K6, K7, K8 have closed-form Grams (K9 and K10 are "
         "outputs of the extension search), got k = "
      << k;
  return FloorTargetGram(k);
}

IntMat ChainBasis(const ChainSeed &seed, int k) {
  CHECK(6 <= k && k <= 8) << "ChainBasis: k must be 6..8, got " << k;
  std::vector<IntVec> rows;
  for (int i = 0; i < k; ++i)
    rows.push_back(seed.e8_basis.RowVec(i));
  return IntMat::FromRows(rows);
}

void CheckChainNesting(const IntMat &basis, const Int &scale) {
  const long k = basis.Rows();
  CHECK(6 <= k && k <= 10) << "CheckChainNesting: rank must be 6..10, got " << k;
  // Rows 0..j-1 span K_j by construction; the content of the check is that
  // each prefix has the determinant Theorem 4 says it must.
  for (long j = 6; j <= k; ++j) {
    std::vector<IntVec> rows;
    for (long i = 0; i < j; ++i)
      rows.push_back(basis.RowVec(i));
    const IntMat g = linalg::ActualGram(IntMat::FromRows(rows), scale);
    CHECK_EQ(linalg::Det(g), ChainDet(static_cast<int>(j)))
        << "chain prefix of rank " << j << " has determinant " << linalg::Det(g)
        << ", expected " << ChainDet(static_cast<int>(j));
  }
}

int ChainRank(const std::string &name) {
  if (name == "E6" || name == "K6")
    return 6;
  if (name == "E7" || name == "K7")
    return 7;
  if (name == "E8" || name == "K8")
    return 8;
  if (name == "K9")
    return 9;
  if (name == "K10")
    return 10;
  return 0;
}

std::vector<PackingSpec> MakeChainSections(const lattices::P48Lattice &p48) {
  return MakeChainSections(p48, BuildChainSeed(p48));
}

std::vector<PackingSpec> MakeChainSections(const lattices::P48Lattice &p48,
                                           const ChainSeed &seed) {
  // delta^2 = s^2 ((6 - beta)/4)^(48-k) / det K (Theorem 1; Thm 4 gives
  // det L = det K).
  Factored d42 = Factored::PrimePower(3, 35); // (3/2)^42 / 3^7 = 3^35 / 2^42
  d42 /= Factored::PrimePower(2, 42);
  Factored d41 =
      Factored::PrimePower(3, 34); // (3/2)^41 / (2*3^7) = 3^34 / 2^42
  d41 /= Factored::PrimePower(2, 42);
  Factored d40 = Factored::PrimePower(3, 32); // (3/2)^40 / 3^8 = 3^32 / 2^40
  d40 /= Factored::PrimePower(2, 40);

  auto make = [&p48, &seed](const std::string &name, int k,
                            const Factored &delta2) {
    const IntMat kb = ChainBasis(seed, k);
    const IntMat target = ChainGram(k);
    CHECK(linalg::Gram(kb) == linalg::ScaleGram(target, p48.scale))
        << name << ": k-basis has the wrong Gram matrix";
    CHECK_EQ(linalg::Det(target), ChainDet(k))
        << name << ": Gram determinant disagrees with the chain table";
    return MakeBareSectionSpec(name, p48.basis, p48.scale, Rat(6), kb,
                               Rat(linalg::Det(target)), delta2,
                               /*check_min_norm=*/false);
  };
  return {
      make(p48.name + "-chain-K6-dim42", 6, d42),
      make(p48.name + "-chain-K7-dim41", 7, d41),
      make(p48.name + "-chain-K8-dim40", 8, d40),
  };
}

} // namespace antipode::core
