#include "antipode/linalg/lattice_ops.h"

#include "antipode/linalg/linalg.h"

#include "gtest/gtest.h"

#include <algorithm>
#include <numeric>
#include <vector>

namespace antipode {
namespace {

IntMat Identity(int n) { return IntMat::Identity(n); }

// A_n = { x in Z^{n+1} : sum = 0 }, kissing number n(n+1), min norm 2.
IntMat RootAn(int n) {
  IntMat ones(1, n + 1);
  for (int j = 0; j <= n; ++j)
    ones.Set(0, j, 1);
  return IntersectOrthogonal(Identity(n + 1), ones);
}

// D_n = { x in Z^n : sum even }, kissing number 2n(n-1), min norm 2.
IntMat RootDn(int n) {
  std::vector<IntVec> gens;
  for (int i = 0; i + 1 < n; ++i) {
    IntVec v(n);
    v.Set(i, 1);
    v.Set(i + 1, -1);
    gens.push_back(std::move(v));
  }
  IntVec e01(n);
  e01.Set(0, 1);
  e01.Set(1, 1);
  gens.push_back(std::move(e01));
  return HermiteBasis(IntMat::FromRows(gens));
}

// 2*E8 in integer coordinates: min norm 8, kissing 240.
IntMat TwoE8() {
  std::vector<IntVec> gens;
  gens.push_back(IntVec(8, 1L));
  for (int i = 0; i + 1 < 8; ++i) {
    IntVec v(8);
    v.Set(i, 2);
    v.Set(i + 1, -2);
    gens.push_back(std::move(v));
  }
  IntVec two_e01(8);
  two_e01.Set(0, 2);
  two_e01.Set(1, 2);
  gens.push_back(std::move(two_e01));
  return HermiteBasis(IntMat::FromRows(gens));
}

TEST(LatticeOps, LLLPreservesLattice) {
  // Z^3 given by a skew basis; after LLL, still spans Z^3 (min norm 1).
  IntMat B = {{1, 2, 3}, {0, 1, 2}, {0, 0, 1}};
  IntMat R = LLLReduce(B);
  EXPECT_EQ(Det(Gram(R)), Int(1));
  EXPECT_EQ(MinNorm2(B), Int(1));
}

TEST(LatticeOps, KissingA4) {
  IntMat a4 = RootAn(4);
  EXPECT_EQ(MinNorm2(a4), Int(2));
  auto vs = EnumerateShortVectors(a4, Int(2));
  EXPECT_EQ(vs.size(), 20u); // 4*5
  for (const auto &v : vs)
    EXPECT_EQ(Norm2(v), Int(2));
}

TEST(LatticeOps, KissingD4) {
  IntMat d4 = RootDn(4);
  EXPECT_EQ(Det(Gram(d4)), Int(4));
  EXPECT_EQ(MinNorm2(d4), Int(2));
  auto vs = EnumerateShortVectors(d4, Int(2));
  EXPECT_EQ(vs.size(), 24u);
}

TEST(LatticeOps, KissingD5) {
  IntMat d5 = RootDn(5);
  auto vs = EnumerateShortVectors(d5, Int(2));
  EXPECT_EQ(vs.size(), 40u); // 2*5*4
}

TEST(LatticeOps, KissingE8) {
  IntMat e8 = TwoE8();
  EXPECT_EQ(Det(Gram(e8)), Int(65536)); // 4^8, since 2*E8 scales Gram by 4
  EXPECT_EQ(MinNorm2(e8), Int(8));
  auto vs = EnumerateShortVectors(e8, Int(8));
  EXPECT_EQ(vs.size(), 240u);
}

TEST(LatticeOps, VisitMatchesEnumerate) {
  // The streaming visitor must see exactly the vectors the collecting API
  // returns (D4, kissing 24), and report a fully explored tree.
  IntMat d4 = RootDn(4);
  std::vector<IntVec> collected = EnumerateShortVectors(d4, Int(2));
  std::vector<IntVec> visited;
  const bool complete = VisitShortVectors(d4, Int(2), /*one_per_pair=*/false,
                                          [&](const IntVec &v) {
                                            visited.push_back(v);
                                            return true;
                                          });
  EXPECT_TRUE(complete);
  ASSERT_EQ(visited.size(), 24u);
  EXPECT_TRUE(std::equal(visited.begin(), visited.end(), collected.begin(),
                         collected.end()));
}

TEST(LatticeOps, VisitStopsEarly) {
  IntMat d4 = RootDn(4);
  int seen = 0;
  const bool complete = VisitShortVectors(d4, Int(2), /*one_per_pair=*/false,
                                          [&](const IntVec &) {
                                            ++seen;
                                            return seen < 5;
                                          });
  EXPECT_FALSE(complete);
  EXPECT_EQ(seen, 5);
}

TEST(LatticeOps, OnePerPairHalves) {
  IntMat d4 = RootDn(4);
  auto all = EnumerateShortVectors(d4, Int(2), false);
  auto half = EnumerateShortVectors(d4, Int(2), true);
  EXPECT_EQ(all.size(), 24u);
  EXPECT_EQ(half.size(), 12u);
}

// ---- Primitive vector of a prescribed norm ----

TEST(LatticeOps, FindPrimitiveVectorOfNorm2E8) {
  IntMat e8 = TwoE8(); // Gram scaled by 4: minimal norm 8
  for (long q : {8, 16, 24, 32}) {
    bool exhausted = false;
    IntVec v = FindPrimitiveVectorOfNorm2(e8, Int(q), 1'000'000, &exhausted);
    ASSERT_FALSE(v.empty()) << "q = " << q << " exhausted = " << exhausted;
    EXPECT_EQ(Norm2(v), Int(q));
    // Primitive: its coordinates in the basis are coprime.
    IntMat t = SolveIntegerCombination(e8, IntMat::FromRows({v}));
    long g = 0;
    for (long j = 0; j < t.Cols(); ++j)
      g = std::gcd(g, t(0, j).get_si());
    EXPECT_EQ(g, 1) << "q = " << q;
  }
}

TEST(LatticeOps, FindPrimitiveVectorOfNorm2SkipsImprimitive) {
  // In Z^2 the only norm-4 vectors are (+-2, 0), (0, +-2) -- all imprimitive.
  IntVec v =
      FindPrimitiveVectorOfNorm2(Identity(2), Int(4), /*node_budget=*/-1);
  EXPECT_TRUE(v.empty());
  // Norm 5 = 1 + 4 is attained by the primitive (1, 2).
  IntVec w =
      FindPrimitiveVectorOfNorm2(Identity(2), Int(5), /*node_budget=*/-1);
  ASSERT_FALSE(w.empty());
  EXPECT_EQ(Norm2(w), Int(5));
}

// ---- Fiber enumeration: { w : <v,w> = ip, |w|^2 = norm2 } ----

// Brute force over a box, for cross-checking on Z^n.
std::vector<IntVec> BruteFiberZn(int n, const IntVec &v, long ip, long norm2,
                                 long box) {
  std::vector<IntVec> out;
  std::vector<long> w(n, -box);
  while (true) {
    long dot = 0, nrm = 0;
    for (int i = 0; i < n; ++i) {
      dot += w[i] * v[i].get_si();
      nrm += w[i] * w[i];
    }
    if (dot == ip && nrm == norm2) {
      IntVec x(n);
      for (int i = 0; i < n; ++i)
        x.Set(i, w[i]);
      out.push_back(std::move(x));
    }
    int idx = 0;
    for (; idx < n; ++idx) {
      if (++w[idx] <= box)
        break;
      w[idx] = -box;
    }
    if (idx == n)
      break;
  }
  return out;
}

TEST(LatticeOps, FiberMatchesBruteForceZ3) {
  const int n = 3;
  IntMat zn = Identity(n);
  IntVec v = {1, 1, 0}; // |v|^2 = 2
  for (long ip = -2; ip <= 2; ++ip)
    for (long norm2 = 1; norm2 <= 9; ++norm2) {
      std::vector<IntVec> got =
          EnumerateFiberVectors(zn, v, Int(ip), Int(norm2));
      std::vector<IntVec> want = BruteFiberZn(n, v, ip, norm2, /*box=*/4);
      EXPECT_EQ(got.size(), want.size())
          << "ip = " << ip << " norm2 = " << norm2;
      for (const IntVec &w : got) {
        EXPECT_EQ(Dot(v, w), Int(ip));
        EXPECT_EQ(Norm2(w), Int(norm2));
      }
    }
}

TEST(LatticeOps, FiberUnattainableInnerProduct) {
  // In 2*Z^2 every inner product with (2,0) is a multiple of 4.
  IntMat b = {{2, 0}, {0, 2}};
  IntVec v = {2, 0};
  EXPECT_TRUE(EnumerateFiberVectors(b, v, Int(2), Int(4)).empty());
  // ... and 4 is attainable, by (2, 0) itself.
  std::vector<IntVec> f = EnumerateFiberVectors(b, v, Int(4), Int(4));
  ASSERT_EQ(f.size(), 1u);
  EXPECT_EQ(f[0], v);
}

// The fiber realizes the V22 section Gram in E8's little brother D4: two norm-2
// roots at inner product 1 span the hexagonal A2.
TEST(LatticeOps, FiberRealizesA2InD4) {
  IntMat d4 = RootDn(4);
  IntVec v = EnumerateShortVectors(d4, Int(2), /*one_per_pair=*/true).front();
  std::vector<IntVec> f = EnumerateFiberVectors(d4, v, Int(1), Int(2));
  ASSERT_FALSE(f.empty());
  for (const IntVec &w : f) {
    IntMat k = IntMat::FromRows({v, w});
    EXPECT_EQ(Det(Gram(k)), Int(3)); // det [[2,1],[1,2]]
  }
}

TEST(LatticeOps, ReduceGramWithTransformE8) {
  // Skew 2*E8's Gram by a shear with large entries; the Gram-space reduction
  // must recover a basis on which the kissing shell is enumerable, and the
  // returned Gram must be exactly U G U^T for the returned unimodular U.
  const IntMat e8 = TwoE8();
  IntMat skew = IntMat::Identity(8);
  for (int i = 0; i + 1 < 8; ++i)
    skew.Set(i, i + 1, 97 + 13 * i); // unit upper-triangular: det 1
  IntMat sb(8, 8);
  fmpz_mat_mul(sb.raw(), skew.raw(), e8.raw()); // sb = skew * e8 basis
  const IntMat g = Gram(sb);

  IntMat u;
  const IntMat red = ReduceGramWithTransform(g, &u);
  EXPECT_TRUE(abs(Det(u)) == Int(1));
  IntMat ug(8, 8), ut(8, 8), ugut(8, 8);
  fmpz_mat_mul(ug.raw(), u.raw(), g.raw());     // ug = U * G
  fmpz_mat_transpose(ut.raw(), u.raw());        // ut = U^T
  fmpz_mat_mul(ugut.raw(), ug.raw(), ut.raw()); // ugut = U * G * U^T
  EXPECT_TRUE(red == ugut);

  // Isometry invariants survive: det, min norm, kissing number.
  EXPECT_EQ(Det(red), Det(g));
  const std::vector<IntVec> shell = EnumerateGramVectors(red, Int(8));
  EXPECT_EQ(shell.size(), 240u);
  for (const IntVec &y : shell)
    EXPECT_TRUE(QuadForm(red, y) == Int(8));
}

TEST(LatticeOps, EnumerateGramVectorsLimitAndBudget) {
  const IntMat g = Gram(TwoE8());
  // A leaf limit returns at most that many vectors (post-filter it may be
  // fewer, but E8's shell has no float-margin junk at radius 8).
  const std::vector<IntVec> some =
      EnumerateGramVectors(g, Int(8), /*one_per_pair=*/false, /*limit=*/10);
  EXPECT_EQ(some.size(), 10u);
  bool exhausted = false;
  const std::vector<IntVec> budgeted =
      EnumerateGramVectors(g, Int(8), /*one_per_pair=*/false, /*limit=*/0,
                           /*node_budget=*/5, &exhausted);
  EXPECT_TRUE(exhausted);
  EXPECT_LT(budgeted.size(), 240u);
}

TEST(LatticeOps, FiberLimitStopsEarly) {
  IntMat d4 = RootDn(4);
  IntVec v = EnumerateShortVectors(d4, Int(2), /*one_per_pair=*/true).front();
  std::vector<IntVec> all = EnumerateFiberVectors(d4, v, Int(1), Int(2));
  ASSERT_GT(all.size(), 1u);
  std::vector<IntVec> one =
      EnumerateFiberVectors(d4, v, Int(1), Int(2), /*limit=*/1);
  EXPECT_EQ(one.size(), 1u);
  EXPECT_EQ(Dot(v, one[0]), Int(1));
  EXPECT_EQ(Norm2(one[0]), Int(2));
}

} // namespace
} // namespace antipode
