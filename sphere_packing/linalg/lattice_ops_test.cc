#include "sphere_packing/linalg/lattice_ops.h"

#include "sphere_packing/linalg/linalg.h"

#include "gtest/gtest.h"

#include <algorithm>
#include <numeric>
#include <set>
#include <string>
#include <vector>

namespace antipode::linalg {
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
  EXPECT_EQ(MinNorm2Enumerated(B), Int(1));
}

TEST(LatticeOps, KissingA4) {
  IntMat a4 = RootAn(4);
  EXPECT_EQ(MinNorm2Enumerated(a4), Int(2));
  auto vs = EnumerateShortVectors(a4, Int(2));
  EXPECT_EQ(vs.size(), 20u); // 4*5
  for (const auto &v : vs)
    EXPECT_EQ(Norm2(v), Int(2));
}

TEST(LatticeOps, KissingD4) {
  IntMat d4 = RootDn(4);
  EXPECT_EQ(Det(Gram(d4)), Int(4));
  EXPECT_EQ(MinNorm2Enumerated(d4), Int(2));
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
  EXPECT_EQ(MinNorm2Enumerated(e8), Int(8));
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
  const std::vector<IntVec> shell = EnumerateGramVectorsFloat(red, Int(8));
  EXPECT_EQ(shell.size(), 240u);
  for (const IntVec &y : shell)
    EXPECT_TRUE(QuadForm(red, y) == Int(8));
}

TEST(LatticeOps, EnumerateGramVectorsLimitAndBudget) {
  const IntMat g = Gram(TwoE8());
  // A leaf limit returns at most that many vectors (post-filter it may be
  // fewer, but E8's shell has no float-margin junk at radius 8).
  const std::vector<IntVec> some = EnumerateGramVectorsFloat(
      g, Int(8), /*one_per_pair=*/false, /*limit=*/10);
  EXPECT_EQ(some.size(), 10u);
  bool exhausted = false;
  const std::vector<IntVec> budgeted =
      EnumerateGramVectorsFloat(g, Int(8), /*one_per_pair=*/false, /*limit=*/0,
                                /*node_budget=*/5, &exhausted);
  EXPECT_TRUE(exhausted);
  EXPECT_LT(budgeted.size(), 240u);
}

std::set<std::string> VectorKeys(const std::vector<IntVec> &vs) {
  std::set<std::string> keys;
  for (const IntVec &v : vs) {
    std::string key;
    for (long i = 0; i < v.size(); ++i)
      key += v[i].get_str() + ",";
    EXPECT_TRUE(keys.insert(key).second) << "duplicate vector " << key;
  }
  return keys;
}

TEST(LatticeOps, ExactEnumerationMatchesIndependentBox) {
  // A2 and a skew positive form: exercise rational shifts of both signs,
  // empty coordinate intervals, and vectors exactly on the boundary.
  for (const IntMat &g : {IntMat{{2, -1}, {-1, 2}}, IntMat{{5, 7}, {7, 10}}}) {
    for (long radius = 0; radius <= 12; ++radius) {
      std::vector<IntVec> expected;
      // Cauchy--Schwarz gives |x_i|^2 <= radius*(G^-1)_ii <= 120.
      for (long a = -11; a <= 11; ++a)
        for (long b = -11; b <= 11; ++b) {
          const IntVec v{a, b};
          if ((a || b) && QuadForm(g, v) <= Int(radius))
            expected.push_back(v);
        }
      EXPECT_EQ(VectorKeys(EnumerateGramVectorsExact(g, Int(radius))),
                VectorKeys(expected));
    }
  }
}

TEST(LatticeOps, ExactEnumerationBeyondDoublePrecision) {
  // The two diagonal entries collapse to the same double, yet only one pair
  // belongs to the ball. Scaling further exercises arbitrary precision.
  const Int a("10000000000000000000000000000000000000000");
  IntMat g(2, 2);
  g.Set(0, 0, a);
  g.Set(1, 1, a + 1);
  EXPECT_EQ(VectorKeys(EnumerateGramVectorsExact(g, a)),
            VectorKeys({IntVec{1, 0}, IntVec{-1, 0}}));
  EXPECT_EQ(EnumerateGramVectorsExact(g, a + 1).size(), 4u);

  // A unimodularly skewed Z^2: short vectors have coefficients too large to
  // fit in a machine integer. A long/double coefficient loop would lose them.
  g.Set(0, 0, 1);
  g.Set(0, 1, a);
  g.Set(1, 0, a);
  g.Set(1, 1, a * a + 1);
  const auto vs = EnumerateGramVectorsExact(g, Int(1));
  IntVec skew_pos(2), skew_neg(2);
  skew_pos.Set(0, -a);
  skew_pos.Set(1, 1);
  skew_neg.Set(0, a);
  skew_neg.Set(1, -1);
  EXPECT_EQ(VectorKeys(vs),
            VectorKeys({IntVec{1, 0}, IntVec{-1, 0}, skew_pos, skew_neg}));
}

TEST(LatticeOps, ExactEnumerationE8Shell) {
  const IntMat g = Gram(TwoE8());
  const auto vs = EnumerateGramVectorsExact(g, Int(8));
  EXPECT_EQ(VectorKeys(vs).size(), 240u);
  EXPECT_EQ(EnumerateGramVectorsExact(g, Int(8), true).size(), 120u);
  EXPECT_TRUE(EnumerateGramVectorsExact(g, Int(7)).empty());
}

} // namespace
} // namespace antipode::linalg
