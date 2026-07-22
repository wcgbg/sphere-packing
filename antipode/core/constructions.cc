#include "antipode/core/constructions.h"

#include "antipode/core/gram_search.h"
#include "antipode/lattices/leech.h"
#include "antipode/linalg/linalg.h"

#include "absl/log/check.h"
#include "absl/log/log.h"

namespace antipode {
namespace {

// Length-24 integer row supported on the first coordinates.
IntVec Row24(std::initializer_list<long> head) {
  IntVec v(kLeechDim);
  long i = 0;
  for (long x : head)
    v.Set(i++, x);
  return v;
}

RatVec RatRow24(std::initializer_list<Rat> head) {
  RatVec v(kLeechDim);
  long i = 0;
  for (const Rat &x : head)
    v.Set(i++, x);
  return v;
}

} // namespace

Construction MakeV20() {
  Construction c;
  c.name = "V20";
  c.lambda_basis = LeechBasis();
  c.scale = 8;
  c.mu = 4;
  // K = sqrt(2) D4 on the first four coordinates, in units 1/sqrt(8): the
  // vectors 4(e_i +/- e_j). Basis of D4 = {e0-e1, e1-e2, e2-e3, e2+e3}.
  c.k_basis = IntMat::FromRows({
      Row24({4, -4, 0, 0}),
      Row24({0, 4, -4, 0}),
      Row24({0, 0, 4, -4}),
      Row24({0, 0, 4, 4}),
  });
  // S = (1/sqrt8){0000, 1111, 2000, 111-1}; U is the first-4-coordinate
  // subspace, so these projections are the integer vectors themselves.
  c.s_points = {
      RatRow24({}),
      RatRow24({1, 1, 1, 1}),
      RatRow24({2, 0, 0, 0}),
      RatRow24({1, 1, 1, -1}),
  };
  c.beta = Rat(1, 2);
  c.expected_det_l = Rat(64);
  c.expected_delta2 = Factored::Prime(7, 20); // 7^20 / 2^62
  c.expected_delta2 /= Factored::Prime(2, 62);
  c.lambda_min_vectors = &LeechMinimalVectors();
  c.expected_kissing = 15360;
  return c;
}

Construction MakeV22() {
  Construction c;
  c.name = "V22";
  c.lambda_basis = LeechBasis();
  c.scale = 8;
  c.mu = 4;
  // K = sqrt(2) A2 on the first three coordinates: the vectors 4(e_i - e_j).
  c.k_basis = IntMat::FromRows({
      Row24({4, -4, 0}),
      Row24({0, 4, -4}),
  });
  // S: projections onto the sum-zero plane of the lifts (a,a,a), (a+2,a,a),
  // (a,a-2,a) -> 0, (4/3,-2/3,-2/3), (2/3,-4/3,2/3).
  c.s_points = {
      RatRow24({}),
      RatRow24({Rat(4, 3), Rat(-2, 3), Rat(-2, 3)}),
      RatRow24({Rat(2, 3), Rat(-4, 3), Rat(2, 3)}),
  };
  c.beta = Rat(1, 3);
  c.expected_det_l = Rat(12);
  c.expected_delta2 = Factored::Prime(11, 22); // 11^22 / (2^46 3^21)
  c.expected_delta2 /= Factored::Prime(2, 46);
  c.expected_delta2 /= Factored::Prime(3, 21);
  c.lambda_min_vectors = &LeechMinimalVectors();
  c.expected_kissing = 41472;
  return c;
}

namespace {

constexpr int kN48 = 48;

// 6(e_i +/- e_j) in units 1/(2 sqrt 3): this is sqrt(3)(e_i +/- e_j), a norm-6
// vector of P48 lying in the A/D root directions used for the sections.
IntVec RootVec(int i, int j, int sign) {
  IntVec v(kN48);
  v.Set(i, 6);
  v.Set(j, 6 * sign);
  return v;
}

} // namespace

// The dual basis of K inside U, in ambient scaled coordinates: points m_i with
// <m_i, k_j>_actual = delta_ij, i.e. m_i = scale * sum_l (G_K^{-1})_il K_l.
std::vector<RatVec> DualBasisRows(const IntMat &k_basis, const Int &scale) {
  const long k = k_basis.Rows();
  const long n = k_basis.Cols();
  RatMat gkinv = InverseRat(Gram(k_basis));
  std::vector<RatVec> mdual;
  mdual.reserve(k);
  Rat coef, t; // reused scratch; accumulation stays in-place in each m
  for (long i = 0; i < k; ++i) {
    RatVec m(n);
    for (long l = 0; l < k; ++l) {
      // coef = scale * G_K^{-1}(i,l)
      fmpq_mul_fmpz(coef.raw(), gkinv.Entry(i, l), scale.raw());
      if (fmpq_is_zero(coef.raw())) // skip coef == 0
        continue;
      for (long d = 0; d < n; ++d) {
        if (fmpz_is_zero(k_basis.Entry(l, d))) // skip K(l,d) == 0
          continue;
        fmpq_mul_fmpz(t.raw(), coef.raw(),
                      k_basis.Entry(l, d));  // t = coef * K(l,d)
        fmpq_add(m.at(d), m.at(d), t.raw()); // m_d += t
      }
    }
    mdual.push_back(std::move(m));
  }
  return mdual;
}

std::vector<RatVec> ClusterToSPoints(const IntMat &k_basis, const Int &scale,
                                     const IntMat &cluster) {
  const long n = k_basis.Cols();
  const std::vector<RatVec> mdual = DualBasisRows(k_basis, scale);
  std::vector<RatVec> s(1, RatVec(n)); // u_0 = 0
  for (long i = 0; i < cluster.Rows(); ++i) {
    RatVec u(n);
    for (long j = 0; j < cluster.Cols(); ++j)
      if (!fmpz_is_zero(cluster.Entry(i, j)))      // skip y_ij == 0
        u.AddScaled(mdual[j], Rat(cluster(i, j))); // u += y_ij * m_j
    s.push_back(std::move(u));
  }
  return s;
}

namespace {

// Recursively extend `chosen` (indices into a distance matrix) to a size-s
// clique whose pairwise squared distances are all <= beta and whose maximum is
// exactly beta. Returns the clique indices, or empty if none.
std::vector<int> SearchClique(const RatMat &dist2, const Rat &beta, int s,
                              std::vector<int> *chosen, int start) {
  if (static_cast<int>(chosen->size()) == s) {
    Rat mx = 0;
    for (size_t x = 0; x < chosen->size(); ++x)
      for (size_t y = x + 1; y < chosen->size(); ++y) {
        Rat d = dist2((*chosen)[x], (*chosen)[y]);
        if (d > mx)
          mx = d;
      }
    if (mx == beta)
      return *chosen;
    return {};
  }
  const long m = dist2.Rows();
  for (int c = start; c < m; ++c) {
    bool ok = true;
    for (int p : *chosen)
      if (dist2(c, p) > beta) {
        ok = false;
        break;
      }
    if (!ok)
      continue;
    chosen->push_back(c);
    std::vector<int> r = SearchClique(dist2, beta, s, chosen, c + 1);
    if (!r.empty())
      return r;
    chosen->pop_back();
  }
  return {};
}

// Antipode set S in M = K*: s points including 0 with pairwise squared distance
// <= beta and maximum exactly beta. Found by enumerating M near the origin and
// searching for such an s-clique.
std::vector<RatVec> FindAntipodeSet(const IntMat &K, int s, const Rat &beta,
                                    const Int &scale) {
  const long k = K.Rows();
  std::vector<RatVec> mdual = DualBasisRows(K, scale);

  // Enumerate lattice points of M within squared distance beta of the origin.
  std::vector<RatVec> cand = {RatVec(kN48)};
  const int R = 3;
  std::vector<int> a(k, -R);
  while (true) {
    bool nonzero = false;
    for (int x : a)
      if (x != 0)
        nonzero = true;
    if (nonzero) {
      RatVec p(kN48);
      for (long i = 0; i < k; ++i)
        if (a[i] != 0)
          p.AddScaled(mdual[i], Rat(a[i])); // p += a[i] * mdual[i]
      if (Dot(p, p) / scale <= beta) {
        bool dup = false;
        for (const RatVec &q : cand)
          if (p == q) {
            dup = true;
            break;
          }
        if (!dup)
          cand.push_back(std::move(p));
      }
    }
    // odometer over a in [-R, R]^k
    long idx = 0;
    for (; idx < k; ++idx) {
      if (++a[idx] <= R)
        break;
      a[idx] = -R;
    }
    if (idx == k)
      break;
  }
  // Pairwise squared distances between candidates.
  const long m = cand.size();
  RatMat dist2(m, m);
  Rat inv_scale = Rat(1) / Rat(scale);
  for (long i = 0; i < m; ++i)
    for (long j = i + 1; j < m; ++j) {
      RatVec d(kN48);
      for (int x = 0; x < kN48; ++x)
        fmpq_sub(d.at(x), cand[i].at(x), cand[j].at(x)); // d = cand_i - cand_j
      Rat dd = Dot(d, d) * inv_scale;
      dist2.Set(i, j, dd);
      dist2.Set(j, i, dd);
    }

  // Search for an s-subset containing candidate 0 with all pairwise distances
  // <= beta and maximum exactly beta.
  std::vector<int> chosen = {0};
  std::vector<int> found = SearchClique(dist2, beta, s, &chosen, 1);
  CHECK(!found.empty()) << "no antipode set of size " << s << " found";
  std::vector<RatVec> result;
  for (int c : found)
    result.push_back(cand[c]);
  return result;
}

Construction MakeSection(const P48Lattice &p48, const IntMat &k_basis, int s,
                         const Rat &beta, const Rat &det_l,
                         const Factored &delta2, const std::string &name) {
  Construction c;
  c.name = name;
  c.lambda_basis = p48.basis;
  c.scale = p48.scale;
  c.mu = 6;
  c.k_basis = k_basis;
  c.s_points = FindAntipodeSet(k_basis, s, beta, p48.scale);
  c.beta = beta;
  c.expected_det_l = det_l;
  c.expected_delta2 = delta2;
  c.check_min_norm = false; // BuildP48 already established min norm 6
  c.expected_kissing = -1;  // kissing not computed for these
  return c;
}

} // namespace

std::vector<Construction> MakeP48Sections(const P48Lattice &p48) {
  // K = sqrt(3) times A1, A2, A3, D4 on the first coordinates.
  IntMat a1 = IntMat::FromRows({RootVec(0, 1, -1)});
  IntMat a2 = IntMat::FromRows({RootVec(0, 1, -1), RootVec(1, 2, -1)});
  IntMat a3 = IntMat::FromRows(
      {RootVec(0, 1, -1), RootVec(1, 2, -1), RootVec(2, 3, -1)});
  IntMat d4 = IntMat::FromRows({RootVec(0, 1, -1), RootVec(1, 2, -1),
                                RootVec(2, 3, -1), RootVec(2, 3, +1)});

  // delta^2 for l = 47, 46, 45, 44 (see the paper / design notes).
  Factored d47 = Factored::Prime(5, 47); // 35^47 = 5^47 7^47
  d47 *= Factored::Prime(7, 47);
  d47 /= Factored::Prime(2, 140);
  d47 /= Factored::Prime(3, 48);

  Factored d46 = Factored::Prime(13, 46);
  d46 /= Factored::Prime(3, 93);

  Factored d45 = Factored::Prime(17, 45);
  d45 /= Factored::Prime(2, 88);
  d45 /= Factored::Prime(3, 48);

  Factored d44 = Factored::Prime(17, 44);
  d44 /= Factored::Prime(2, 86);
  d44 /= Factored::Prime(3, 48);

  return {
      MakeSection(p48, a1, 2, Rat(1, 6), Rat(6), d47, p48.name + "-dim47"),
      MakeSection(p48, a2, 3, Rat(2, 9), Rat(27), d46, p48.name + "-dim46"),
      MakeSection(p48, a3, 4, Rat(1, 3), Rat(108), d45, p48.name + "-dim45"),
      MakeSection(p48, d4, 4, Rat(1, 3), Rat(324), d44, p48.name + "-dim44"),
  };
}

namespace {

// S = {0} union the dual basis of K inside U: points m_i in M = K* with
// <m_i, k_j>_actual = delta_ij, in ambient scaled coordinates. This is the
// antipode set S (of size s = k+1) used throughout arXiv:2505.02394.
std::vector<RatVec> DualBasisSPoints(const IntMat &k_basis, const Int &scale) {
  std::vector<RatVec> s(1, RatVec(k_basis.Cols())); // u_0 = 0
  for (RatVec &m : DualBasisRows(k_basis, scale))
    s.push_back(std::move(m));
  return s;
}

// Scale an actual Gram matrix into `scale` dot-product units.
IntMat ScaledGram(const IntMat &actual, const Int &scale) {
  IntMat g(actual.Rows(), actual.Cols());
  fmpz_mat_scalar_mul_fmpz(g.raw(), actual.raw(),
                           scale.raw()); // g = scale * actual
  return g;
}

// Common tail for a Leech section: given the realized k-basis, attach the
// antipode set and the paper's expected det L and center density.
Construction FinishLeechSection(const std::string &name, const IntMat &k_basis,
                                const Rat &beta, const Rat &det_l,
                                const Factored &delta2) {
  Construction c;
  c.name = name;
  c.lambda_basis = LeechBasis();
  c.scale = 8;
  c.mu = 4;
  c.k_basis = k_basis;
  c.s_points = DualBasisSPoints(k_basis, c.scale);
  c.beta = beta;
  c.expected_det_l = det_l;
  c.expected_delta2 = delta2;
  // The paper reports no kissing number for these, and the base-sphere
  // neighbour count is only the true kissing number when every nonzero S-point
  // has norm exactly beta (which fails when the dual basis has sub-beta
  // vectors, e.g. dims 19 and 21), so it is left uncomputed rather than
  // reported unverified.
  c.expected_kissing = -1;
  return c;
}

// Common tail for a P48 section built from a hardcoded (harvested) k-basis. The
// Gram matrix is re-checked here so corrupted data fails loudly rather than as
// a downstream density mismatch.
Construction FinishP48Section(const P48Lattice &p48, const std::string &name,
                              const IntMat &k_basis, const IntMat &gram_actual,
                              const Rat &beta, const Rat &det_l,
                              const Factored &delta2) {
  CHECK(Gram(k_basis) == ScaledGram(gram_actual, p48.scale))
      << name << ": harvested k-basis has the wrong Gram matrix";
  Construction c;
  c.name = name;
  c.lambda_basis = p48.basis;
  c.scale = p48.scale;
  c.mu = 6;
  c.k_basis = k_basis;
  c.s_points = DualBasisSPoints(k_basis, c.scale);
  c.beta = beta;
  c.expected_det_l = det_l;
  c.expected_delta2 = delta2;
  c.check_min_norm = false; // BuildP48 already established min norm 6
  c.expected_kissing = -1;
  return c;
}

} // namespace

std::vector<Construction> MakeLeechSections() {
  const std::vector<IntVec> &pool = LeechMinimalVectors();
  const IntMat &lam = LeechBasis();

  // Dimension 23: K = [6], realized by a single norm-6 Leech vector (scaled
  // 48).
  Factored d23 = Factored::Prime(23, 23); // 23^23 / (2^68 3^24)
  d23 /= Factored::Prime(2, 68);
  d23 /= Factored::Prime(3, 24);
  IntVec v23 = FindSumVector(pool, Int(48));
  CHECK(!v23.empty()) << "dim 23: no norm-6 vector found";
  Construction a23 = FinishLeechSection("A23", IntMat::FromRows({v23}),
                                        Rat(1, 6), Rat(6), d23);

  // Dimension 21: K = [[4,-2,-1],[-2,4,-1],[-1,-1,4]].
  Factored d21 = Factored::Prime(43, 21); // 43^21 / (2^82 3^23)
  d21 /= Factored::Prime(2, 82);
  d21 /= Factored::Prime(3, 23);
  IntMat k21 = FindSectionInPool(
      pool, ScaledGram({{4, -2, -1}, {-2, 4, -1}, {-1, -1, 4}}, Int(8)), lam,
      /*max_start=*/1);
  CHECK(!k21.Empty()) << "dim 21: failed to realize K";
  Construction a21 = FinishLeechSection("A21", k21, Rat(5, 12), Rat(36), d21);

  // Dimension 20: K = 5 I - J (4x4).
  Factored d20 = Factored::Prime(3, 40); // 3^40 / (2^20 5^21)
  d20 /= Factored::Prime(2, 20);
  d20 /= Factored::Prime(5, 21);
  IntMat k20 = FindSectionInPool(
      pool,
      ScaledGram(
          {{4, -1, -1, -1}, {-1, 4, -1, -1}, {-1, -1, 4, -1}, {-1, -1, -1, 4}},
          Int(8)),
      lam, /*max_start=*/1);
  CHECK(!k20.Empty()) << "dim 20: failed to realize K";
  Construction a20 = FinishLeechSection("A20", k20, Rat(2, 5), Rat(125), d20);

  // Dimension 19: K = M^{-1} for the paper's 5x5 matrix M.
  Factored d19 = Factored::Prime(13, 19); // 13^19 / (3^18 5^21)
  d19 /= Factored::Prime(3, 18);
  d19 /= Factored::Prime(5, 21);
  IntMat k19 = FindSectionInPool(pool,
                                 ScaledGram({{4, 0, 0, -1, -1},
                                             {0, 4, 0, -2, -1},
                                             {0, 0, 4, -1, -2},
                                             {-1, -2, -1, 4, 0},
                                             {-1, -1, -2, 0, 4}},
                                            Int(8)),
                                 lam, /*max_start=*/1);
  CHECK(!k19.Empty()) << "dim 19: failed to realize K";
  Construction a19 = FinishLeechSection("A19", k19, Rat(8, 15), Rat(300), d19);

  return {a23, a21, a20, a19};
}

std::vector<Construction> MakeNewP48Sections(const P48Lattice &p48) {
  // Section vectors (P48p, units 1/(2 sqrt 3)) harvested once by an offline
  // pool search; their Gram matrices are re-verified below
  // and by RunConstruction on every run.
  IntMat k47 = {
      {2,  0, 2,  0,  0, 0, -2, 2, 0, 0, 0,  -2, -2, 0, -2, 0,
       2,  0, -2, 0,  2, 0, 0,  2, 0, 0, -2, -2, 0,  0, -2, -2,
       -2, 0, 0,  -4, 2, 2, 0,  0, 0, 0, -2, 0,  -2, 0, 0,  0},
  };
  IntMat k45 = {
      {2,  0, 0,  0,  0, 0, 0, 2, 0, 0, 0, -2, 0, 0, 0, 0,
       0,  0, -2, 0,  0, 0, 0, 2, 0, 0, 0, -4, 0, 2, 2, -2,
       -2, 0, -2, -2, 2, 2, 0, 2, 0, 0, 0, 0,  0, 0, 0, 0},
      {0, 0, 2, 0,  0, 0, -2, 0,  0, 0, 0,  0, -2, 0,  -2, 0,
       2, 0, 0, 0,  2, 0, 0,  0,  0, 0, -2, 2, 0,  -2, -4, 0,
       0, 0, 2, -2, 0, 0, 0,  -2, 0, 0, -2, 0, -2, 0,  0,  0},
      {0,  2, -2, 0, 0,  0, 0, -4, 0,  -2, 0, 0, 0, 0, 2, 0,
       -2, 0, 0,  2, 0,  0, 0, -2, 0,  0,  2, 0, 0, 0, 0, 2,
       0,  0, 0,  2, -2, 0, 0, 0,  -2, 0,  0, 0, 2, 0, 0, 2},
  };
  IntMat k44 = {
      {2,  0, 0,  0,  0, 0, 0, 2, 0, 0, 0, -2, 0, 0, 0, 0,
       0,  0, -2, 0,  0, 0, 0, 2, 0, 0, 0, -4, 0, 2, 2, -2,
       -2, 0, -2, -2, 2, 2, 0, 2, 0, 0, 0, 0,  0, 0, 0, 0},
      {0, 0, 2, 0,  0, 0, -2, 0,  0, 0, 0,  0, -2, 0,  -2, 0,
       2, 0, 0, 0,  2, 0, 0,  0,  0, 0, -2, 2, 0,  -2, -4, 0,
       0, 0, 2, -2, 0, 0, 0,  -2, 0, 0, -2, 0, -2, 0,  0,  0},
      {1,  1,  1,  -1, -1, -1, 1,  -1, 1,  -1, 1, 3,  1,  -1, 1, -1,
       -1, -1, 1,  1,  -1, 1,  -1, -1, -1, 1,  1, 1,  -1, -1, 1, 1,
       1,  -1, -3, 1,  -1, 1,  1,  1,  -1, -1, 3, -1, -1, 1,  1, 1},
      {-2, -2, -2, 0,  2, 0,  2, 0, 0, 2, 0, -2, 0, 2, 0,  0,
       0,  0,  0,  -2, 0, 0,  0, 0, 0, 0, 0, 2,  2, 0, 2,  0,
       0,  0,  0,  0,  0, -4, 0, 0, 2, 0, 0, 0,  0, 0, -2, 0},
  };

  Factored d47 = Factored::Prime(47, 47); // 47^47 / 2^236
  d47 /= Factored::Prime(2, 236);

  Factored d45 = Factored::Prime(23, 45); // 23^45 / 2^183
  d45 /= Factored::Prime(2, 183);

  Factored d44 = Factored::Prime(157, 44); // 157^44 / (2^44 5^43 11^46)
  d44 /= Factored::Prime(2, 44);
  d44 /= Factored::Prime(5, 43);
  d44 /= Factored::Prime(11, 46);

  IntMat g47 = {{8}};
  IntMat g45 = {{6, -2, -2}, {-2, 6, -2}, {-2, -2, 6}};
  IntMat g44 = {
      {6, -2, -1, -1}, {-2, 6, -2, -1}, {-1, -2, 6, -2}, {-1, -1, -2, 6}};

  return {
      FinishP48Section(p48, "A47", k47, g47, Rat(1, 8), Rat(8), d47),
      FinishP48Section(p48, "A45", k45, g45, Rat(1, 4), Rat(128), d45),
      FinishP48Section(p48, "A44", k44, g44, Rat(16, 55), Rat(605), d44),
  };
}

std::vector<Construction> MakeCor8P48Sections(const P48Lattice &p48) {
  // Bases (P48p, units 1/(2 sqrt 3)) harvested once offline by an early
  // realize_gram_main run over the Cor. 8 targets; each Gram is re-verified
  // against its computed Cor. 8 target below and everything again by
  // RunConstruction. Complements: sqrt(3)D5, sqrt(3)D6, sqrt(3)D7, S7, S8, S9.
  IntMat k43 = {
      {0,  2, -2, 0,  0, 0, 0, 0,  0, 0,  0,  0, 0,  0, 0,  0,
       0,  0, 0,  0,  0, 0, 0, 0,  0, -2, 4,  0, 0,  0, -2, 2,
       -2, 2, 0,  -2, 0, 2, 0, -2, 0, 2,  -2, 2, -2, 0, 0,  0},
      {0, 0,  2, -2, 0,  0, 0, 0, 0,  0, 0,  0,  0, 0,  0, 0,
       0, 0,  0, 0,  0,  0, 0, 0, 0,  0, -2, 4,  0, 0,  0, -2,
       2, -2, 2, 0,  -2, 0, 2, 0, -2, 0, 2,  -2, 2, -2, 0, 0},
      {0,  0, 0,  2, -2, 0,  0, 0, 0, 0,  0, 0,  0,  0, 0,  0,
       0,  0, 0,  0, 0,  0,  0, 0, 0, 0,  0, -2, 4,  0, 0,  0,
       -2, 2, -2, 2, 0,  -2, 0, 2, 0, -2, 0, 2,  -2, 2, -2, 0},
      {0, 0,  0, 0,  2, -2, 0,  0, 0, 0, 0,  0, 0,  0,  0, 0,
       0, 0,  0, 0,  0, 0,  0,  0, 0, 0, 0,  0, -2, 4,  0, 0,
       0, -2, 2, -2, 2, 0,  -2, 0, 2, 0, -2, 0, 2,  -2, 2, -2},
      {0, 0, 0, 0, 2, 2, 0, 0,  0, 0,  0,  0,  0,  0,  0, 0,
       0, 0, 0, 0, 0, 0, 0, 0,  2, -2, -2, -2, -4, -2, 2, 2,
       2, 0, 0, 0, 0, 2, 0, -2, 0, 2,  0,  -2, 0,  0,  0, 0},
  };
  IntMat k42 = {
      {0,  2, -2, 0,  0, 0, 0, 0,  0, 0,  0,  0, 0,  0, 0,  0,
       0,  0, 0,  0,  0, 0, 0, 0,  0, -2, 4,  0, 0,  0, -2, 2,
       -2, 2, 0,  -2, 0, 2, 0, -2, 0, 2,  -2, 2, -2, 0, 0,  0},
      {0, 0,  2, -2, 0,  0, 0, 0, 0,  0, 0,  0,  0, 0,  0, 0,
       0, 0,  0, 0,  0,  0, 0, 0, 0,  0, -2, 4,  0, 0,  0, -2,
       2, -2, 2, 0,  -2, 0, 2, 0, -2, 0, 2,  -2, 2, -2, 0, 0},
      {0,  0, 0,  2, -2, 0,  0, 0, 0, 0,  0, 0,  0,  0, 0,  0,
       0,  0, 0,  0, 0,  0,  0, 0, 0, 0,  0, -2, 4,  0, 0,  0,
       -2, 2, -2, 2, 0,  -2, 0, 2, 0, -2, 0, 2,  -2, 2, -2, 0},
      {0, 0,  0, 0,  2, -2, 0,  0, 0, 0, 0,  0, 0,  0,  0, 0,
       0, 0,  0, 0,  0, 0,  0,  0, 0, 0, 0,  0, -2, 4,  0, 0,
       0, -2, 2, -2, 2, 0,  -2, 0, 2, 0, -2, 0, 2,  -2, 2, -2},
      {0, 0, 0, 0, 0,  2, 0, 0, 0,  0, 0,  0,  0,  0,  0, 0,
       0, 0, 0, 0, 2,  0, 0, 0, 2,  0, -2, 0,  -2, -2, 2, 0,
       0, 2, 0, 0, -2, 2, 0, 0, -2, 0, 0,  -2, -4, 2,  0, 2},
      {0, 0, 0,  0, 0,  2, 0, 0,  0, 0,  0, 0,  0, 0,  0,  0,
       0, 0, 0,  0, -2, 0, 0, 0,  0, -2, 0, -2, 0, -4, 0,  2,
       2, 0, -2, 2, 0,  0, 2, -2, 0, 2,  2, 0,  2, 0,  -2, 0},
  };
  IntMat k41d = {
      {0,  2, -2, 0,  0, 0, 0, 0,  0, 0,  0,  0, 0,  0, 0,  0,
       0,  0, 0,  0,  0, 0, 0, 0,  0, -2, 4,  0, 0,  0, -2, 2,
       -2, 2, 0,  -2, 0, 2, 0, -2, 0, 2,  -2, 2, -2, 0, 0,  0},
      {0, 0,  2, -2, 0,  0, 0, 0, 0,  0, 0,  0,  0, 0,  0, 0,
       0, 0,  0, 0,  0,  0, 0, 0, 0,  0, -2, 4,  0, 0,  0, -2,
       2, -2, 2, 0,  -2, 0, 2, 0, -2, 0, 2,  -2, 2, -2, 0, 0},
      {0,  0, 0,  2, -2, 0,  0, 0, 0, 0,  0, 0,  0,  0, 0,  0,
       0,  0, 0,  0, 0,  0,  0, 0, 0, 0,  0, -2, 4,  0, 0,  0,
       -2, 2, -2, 2, 0,  -2, 0, 2, 0, -2, 0, 2,  -2, 2, -2, 0},
      {0, 0,  0, 0,  2, -2, 0,  0, 0, 0, 0,  0, 0,  0,  0, 0,
       0, 0,  0, 0,  0, 0,  0,  0, 0, 0, 0,  0, -2, 4,  0, 0,
       0, -2, 2, -2, 2, 0,  -2, 0, 2, 0, -2, 0, 2,  -2, 2, -2},
      {0, 0, 0, 0, 0,  2, 0, 0, 0,  0, 0,  0,  0,  0,  0, 0,
       0, 0, 0, 0, 2,  0, 0, 0, 2,  0, -2, 0,  -2, -2, 2, 0,
       0, 2, 0, 0, -2, 2, 0, 0, -2, 0, 0,  -2, -4, 2,  0, 2},
      {1, -1, -1, 1, -1, 1,  -1, -1, -1, -1, 3, 1,  1, 1,  1,  -1,
       1, -1, 1,  1, -3, -1, 1,  1,  -1, -1, 1, -1, 1, -1, -1, 1,
       1, -1, 1,  1, 1,  -1, 1,  -1, 1,  1,  1, 1,  3, -1, -1, -1},
      {-1, 1,  1,  -1, 1,  -1, 1,  1,  1,  1,  -3, -1, -1, -1, -1, 1,
       -1, 1,  -1, -1, -1, 1,  -1, -1, -1, -1, 1,  -1, 1,  -1, -1, 1,
       1,  -1, -3, 1,  1,  -1, 1,  -1, 1,  1,  1,  1,  3,  -1, -1, -1},
  };
  IntMat k41s = {
      {0,  2, -2, 0,  0, 0, 0, 0,  0, 0,  0,  0, 0,  0, 0,  0,
       0,  0, 0,  0,  0, 0, 0, 0,  0, -2, 4,  0, 0,  0, -2, 2,
       -2, 2, 0,  -2, 0, 2, 0, -2, 0, 2,  -2, 2, -2, 0, 0,  0},
      {0, 0,  2, -2, 0,  0, 0, 0, 0,  0, 0,  0,  0, 0,  0, 0,
       0, 0,  0, 0,  0,  0, 0, 0, 0,  0, -2, 4,  0, 0,  0, -2,
       2, -2, 2, 0,  -2, 0, 2, 0, -2, 0, 2,  -2, 2, -2, 0, 0},
      {0,  0, 0,  2, -2, 0,  0, 0, 0, 0,  0, 0,  0,  0, 0,  0,
       0,  0, 0,  0, 0,  0,  0, 0, 0, 0,  0, -2, 4,  0, 0,  0,
       -2, 2, -2, 2, 0,  -2, 0, 2, 0, -2, 0, 2,  -2, 2, -2, 0},
      {0, 0,  0, 0,  2, -2, 0,  0, 0, 0, 0,  0, 0,  0,  0, 0,
       0, 0,  0, 0,  0, 0,  0,  0, 0, 0, 0,  0, -2, 4,  0, 0,
       0, -2, 2, -2, 2, 0,  -2, 0, 2, 0, -2, 0, 2,  -2, 2, -2},
      {0, 0, 0, 0, 0,  2, 0, 0, 0,  0, 0,  0,  0,  0,  0, 0,
       0, 0, 0, 0, 2,  0, 0, 0, 2,  0, -2, 0,  -2, -2, 2, 0,
       0, 2, 0, 0, -2, 2, 0, 0, -2, 0, 0,  -2, -4, 2,  0, 2},
      {0, 0, 0,  0, 0,  2, 0, 0,  0, 0,  0, 0,  0, 0,  0,  0,
       0, 0, 0,  0, -2, 0, 0, 0,  0, -2, 0, -2, 0, -4, 0,  2,
       2, 0, -2, 2, 0,  0, 2, -2, 0, 2,  2, 0,  2, 0,  -2, 0},
      {0, -2, 0,  2, 0,  0, 0, 0, 0, -2, 2,  0,  0,  2, 0, 0,
       0, 0,  0,  0, -2, 0, 0, 0, 0, 0,  -2, -2, -2, 0, 2, 0,
       2, 0,  -2, 2, 2,  0, 2, 0, 0, -2, 0,  -2, 2,  0, 0, 0},
  };
  IntMat k40 = {
      {0,  2, -2, 0,  0, 0, 0, 0,  0, 0,  0,  0, 0,  0, 0,  0,
       0,  0, 0,  0,  0, 0, 0, 0,  0, -2, 4,  0, 0,  0, -2, 2,
       -2, 2, 0,  -2, 0, 2, 0, -2, 0, 2,  -2, 2, -2, 0, 0,  0},
      {0, 0,  2, -2, 0,  0, 0, 0, 0,  0, 0,  0,  0, 0,  0, 0,
       0, 0,  0, 0,  0,  0, 0, 0, 0,  0, -2, 4,  0, 0,  0, -2,
       2, -2, 2, 0,  -2, 0, 2, 0, -2, 0, 2,  -2, 2, -2, 0, 0},
      {0,  0, 0,  2, -2, 0,  0, 0, 0, 0,  0, 0,  0,  0, 0,  0,
       0,  0, 0,  0, 0,  0,  0, 0, 0, 0,  0, -2, 4,  0, 0,  0,
       -2, 2, -2, 2, 0,  -2, 0, 2, 0, -2, 0, 2,  -2, 2, -2, 0},
      {0, 0,  0, 0,  2, -2, 0,  0, 0, 0, 0,  0, 0,  0,  0, 0,
       0, 0,  0, 0,  0, 0,  0,  0, 0, 0, 0,  0, -2, 4,  0, 0,
       0, -2, 2, -2, 2, 0,  -2, 0, 2, 0, -2, 0, 2,  -2, 2, -2},
      {0, 0, 0, 0, 0,  2, 0, 0, 0,  0, 0,  0,  0,  0,  0, 0,
       0, 0, 0, 0, 2,  0, 0, 0, 2,  0, -2, 0,  -2, -2, 2, 0,
       0, 2, 0, 0, -2, 2, 0, 0, -2, 0, 0,  -2, -4, 2,  0, 2},
      {0, 0,  0, 0, 0,  0,  0, 0,  0, 0, 0, 0,  0, 0, 0,  2,
       0, 0,  0, 0, -2, 0,  0, 0,  0, 0, 0, -2, 2, 0, -2, 0,
       2, -2, 0, 0, 0,  -2, 0, -4, 2, 2, 2, 2,  2, 0, -2, 0},
      {0, 0, 0,  0, 0,  0, 0, 0, 0,  0,  0, 0, 0, 0,  0, -2,
       0, 0, 0,  0, -2, 0, 0, 0, -2, -2, 2, 0, 0, -2, 0, 2,
       0, 0, -2, 2, 2,  0, 2, 2, 0,  0,  0, 0, 4, -2, 0, -2},
      {0, -2, 0,  2, 0,  0, 0, 0, 0, -2, 2,  0,  0,  2, 0, 0,
       0, 0,  0,  0, -2, 0, 0, 0, 0, 0,  -2, -2, -2, 0, 2, 0,
       2, 0,  -2, 2, 2,  0, 2, 0, 0, -2, 0,  -2, 2,  0, 0, 0},
  };
  IntMat k39 = {
      {0,  2, -2, 0,  0, 0, 0, 0,  0, 0,  0,  0, 0,  0, 0,  0,
       0,  0, 0,  0,  0, 0, 0, 0,  0, -2, 4,  0, 0,  0, -2, 2,
       -2, 2, 0,  -2, 0, 2, 0, -2, 0, 2,  -2, 2, -2, 0, 0,  0},
      {0, 0,  2, -2, 0,  0, 0, 0, 0,  0, 0,  0,  0, 0,  0, 0,
       0, 0,  0, 0,  0,  0, 0, 0, 0,  0, -2, 4,  0, 0,  0, -2,
       2, -2, 2, 0,  -2, 0, 2, 0, -2, 0, 2,  -2, 2, -2, 0, 0},
      {0,  0, 0,  2, -2, 0,  0, 0, 0, 0,  0, 0,  0,  0, 0,  0,
       0,  0, 0,  0, 0,  0,  0, 0, 0, 0,  0, -2, 4,  0, 0,  0,
       -2, 2, -2, 2, 0,  -2, 0, 2, 0, -2, 0, 2,  -2, 2, -2, 0},
      {0, 0,  0, 0,  2, -2, 0,  0, 0, 0, 0,  0, 0,  0,  0, 0,
       0, 0,  0, 0,  0, 0,  0,  0, 0, 0, 0,  0, -2, 4,  0, 0,
       0, -2, 2, -2, 2, 0,  -2, 0, 2, 0, -2, 0, 2,  -2, 2, -2},
      {0, 0, 0, 0, 0,  2, 0, 0, 0,  0, 0,  0,  0,  0,  0, 0,
       0, 0, 0, 0, 2,  0, 0, 0, 2,  0, -2, 0,  -2, -2, 2, 0,
       0, 2, 0, 0, -2, 2, 0, 0, -2, 0, 0,  -2, -4, 2,  0, 2},
      {0, 0,  0, 0, 0,  0,  0, 0,  0, 0, 0, 0,  0, 0, 0,  2,
       0, 0,  0, 0, -2, 0,  0, 0,  0, 0, 0, -2, 2, 0, -2, 0,
       2, -2, 0, 0, 0,  -2, 0, -4, 2, 2, 2, 2,  2, 0, -2, 0},
      {1,  -1, 1,  -1, 1, 1, -1, -1, 1,  1,  -1, -1, 1,  -1, 1, -3,
       -1, -1, -1, 3,  1, 1, 1,  1,  -1, -1, 1,  1,  -1, -1, 1, 1,
       -1, 1,  -1, 1,  1, 1, 1,  3,  -1, -1, -1, 1,  1,  -1, 1, -1},
      {-1, 1, -1, 1,  -1, -1, 1,  1,  -1, -1, 1,  1,  -1, 1,  -1, -1,
       1,  1, 1,  -3, -1, -1, -1, -1, -1, -1, 1,  1,  -1, -1, 1,  1,
       -1, 1, -1, 1,  1,  1,  1,  3,  -1, -1, -1, -3, 1,  -1, 1,  -1},
      {0, -2, 0,  2, 0,  0, 0, 0, 0, -2, 2,  0,  0,  2, 0, 0,
       0, 0,  0,  0, -2, 0, 0, 0, 0, 0,  -2, -2, -2, 0, 2, 0,
       2, 0,  -2, 2, 2,  0, 2, 0, 0, -2, 0,  -2, 2,  0, 0, 0},
  };

  // delta^2 literals: (3/2)^(48-k) / det, the Cor. 8 record values (pinned
  // independently of prev_results by cor8_targets_test).
  Factored d43 = Factored::Prime(3, 38); // 3^38 / 2^45
  d43 /= Factored::Prime(2, 45);
  Factored d42 = Factored::Prime(3, 36); // 3^36 / 2^44
  d42 /= Factored::Prime(2, 44);
  Factored d41 = Factored::Prime(3, 34); // 3^34 / 2^43
  d41 /= Factored::Prime(2, 43);
  Factored d40 = Factored::Prime(3, 34); // 3^34 / 2^45
  d40 /= Factored::Prime(2, 45);
  Factored d39 = Factored::Prime(3, 32); // 3^32 / (2^41 * 7)
  d39 /= Factored::Prime(2, 41);
  d39 /= Factored::Prime(7, 1);

  auto make = [&p48](const std::string &name, const IntMat &kb,
                     const IntMat &target, const Factored &delta2) {
    CHECK(Gram(kb) == ScaledGram(target, p48.scale))
        << name << ": harvested k-basis has the wrong Gram matrix";
    return MakeSectionConstruction(name, p48.basis, p48.scale, Rat(6), kb,
                                   Rat(Det(target)), delta2,
                                   /*check_min_norm=*/false);
  };
  return {
      make(p48.name + "-cor8-dim43", k43, Cor8ComplementGram(5), d43),
      make(p48.name + "-cor8-dim42", k42, Cor8ComplementGram(6), d42),
      make(p48.name + "-cor8-dim41d", k41d, Cor8ComplementGram(7), d41),
      make(p48.name + "-cor8-dim41s", k41s, Cor8S7Gram(), d41),
      make(p48.name + "-cor8-dim40", k40, Cor8ComplementGram(8), d40),
      make(p48.name + "-cor8-dim39", k39, Cor8ComplementGram(9), d39),
  };
}

Construction MakeSectionConstruction(const std::string &name,
                                     const IntMat &lambda_basis,
                                     const Int &scale, const Rat &mu,
                                     IntMat k_basis, const Rat &expected_det_l,
                                     const Factored &expected_delta2,
                                     bool check_min_norm) {
  Construction c;
  c.name = name;
  c.lambda_basis = lambda_basis;
  c.scale = scale;
  c.mu = mu;
  c.k_basis = std::move(k_basis);
  c.s_points = {RatVec(lambda_basis.Cols())}; // s = 1: the bare section L
  c.beta = 0;
  c.expected_det_l = expected_det_l;
  c.expected_delta2 = expected_delta2;
  c.check_min_norm = check_min_norm;
  c.expected_kissing = -1;
  return c;
}

namespace {

// Paper-frame generators for the Cor. 8 targets (Laminated Lattices, p. 604):
// integer rows in the frame where P48p's minimal vectors include
// v_{+-i,+-j} = (+-3^2, 0^46) and v* = (-2, 1^14, 0^33), with
// <x,y>_actual = dot(x,y)/3. Rows live in Z^15, the support of v*.
constexpr int kCor8FrameDim = 15;

// sqrt(3) D_m on the first m frame coordinates: the standard root basis
// {e_0 - e_1, ..., e_{m-2} - e_{m-1}, e_{m-2} + e_{m-1}} scaled by 3.
std::vector<IntVec> Sqrt3DRows(int m) {
  CHECK_GE(m, 2);
  CHECK_LE(m, kCor8FrameDim);
  std::vector<IntVec> rows;
  for (int i = 0; i + 1 < m; ++i) {
    IntVec v(kCor8FrameDim);
    v.Set(i, 3);
    v.Set(i + 1, -3);
    rows.push_back(std::move(v));
  }
  IntVec v(kCor8FrameDim);
  v.Set(m - 2, 3);
  v.Set(m - 1, 3);
  rows.push_back(std::move(v));
  return rows;
}

IntVec Cor8VStar() {
  IntVec v(kCor8FrameDim);
  v.Set(0, -2);
  for (int i = 1; i < kCor8FrameDim; ++i)
    v.Set(i, 1);
  return v;
}

// Actual Gram of integer generator rows under <x,y>_actual = dot(x,y)/div;
// CHECK-fails unless every pairwise dot is divisible by div.
IntMat ActualGramOfRows(const std::vector<IntVec> &rows, long div) {
  const long k = rows.size();
  const Int d(div);
  IntMat g(k, k);
  for (long i = 0; i < k; ++i)
    for (long j = i; j < k; ++j) {
      Int dot = Dot(rows[i], rows[j]);
      CHECK(dot % d == Int(0)) << "generator dot not divisible by " << div;
      Int q = dot / d;
      g.Set(i, j, q);
      g.Set(j, i, q);
    }
  return g;
}

// S_n = <sqrt(3) D_{n-1}, v*>: the glue vector v* sticks out of the first
// n-1 coordinates, so the span is n-dimensional (Cor. 8 proof).
IntMat SnGram(int n) {
  std::vector<IntVec> rows = Sqrt3DRows(n - 1);
  rows.push_back(Cor8VStar());
  return ActualGramOfRows(rows, 3);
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

IntMat Cor8ComplementGram(int k) {
  switch (k) {
  case 5:
    return ActualGramOfRows(Sqrt3DRows(5), 3);
  case 6:
    return ActualGramOfRows(Sqrt3DRows(6), 3);
  case 7:
    return ActualGramOfRows(Sqrt3DRows(7), 3);
  case 8:
    return SnGram(8);
  case 9:
    return SnGram(9);
  default:
    LOG(FATAL) << "Cor8ComplementGram: k must be 5..9, got " << k;
  }
}

IntMat Cor8S7Gram() { return SnGram(7); }

IntMat FloorTargetGram(int k) { return EnScaledGram(k, 3); }

IntMat EnScaledGram(int k, long m) {
  CHECK(6 <= k && k <= 8) << "EnScaledGram: k must be 6..8, got " << k;
  // Sqrt3ERows stores 6*root, so dot/36 is the Cartan Gram; scale it by m.
  IntMat cartan = ActualGramOfRows(Sqrt3ERows(k), 36);
  IntMat g(k, k);
  fmpz_mat_scalar_mul_si(g.raw(), cartan.raw(), m); // g = m * cartan
  return g;
}

} // namespace antipode
