#include "sphere_packing/core/cs96_sections.h"

#include "sphere_packing/core/section_spec.h"
#include "sphere_packing/linalg/linalg.h"

#include "absl/log/check.h"

#include <utility>
#include <vector>

namespace antipode::core {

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
  std::vector<RatVec> cand = {RatVec(lattices::kP48Dim)};
  const int R = 3;
  std::vector<int> a(k, -R);
  while (true) {
    bool nonzero = false;
    for (int x : a)
      if (x != 0)
        nonzero = true;
    if (nonzero) {
      RatVec p(lattices::kP48Dim);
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
      RatVec d(lattices::kP48Dim);
      for (int x = 0; x < lattices::kP48Dim; ++x)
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

PackingSpec MakeSection(const lattices::P48Lattice &p48, const IntMat &k_basis,
                        int s, const Rat &beta, const Rat &det_l,
                        const Factored &delta2, const std::string &name) {
  PackingSpec c;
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
  return c;
}

} // namespace

std::vector<PackingSpec> MakeCs96P48Sections(const lattices::P48Lattice &p48) {
  // K = sqrt(3) times A1, A2, A3, D4 on the first coordinates.
  IntMat a1 = IntMat::FromRows({lattices::P48RootVector(0, 1, -1)});
  IntMat a2 = IntMat::FromRows(
      {lattices::P48RootVector(0, 1, -1), lattices::P48RootVector(1, 2, -1)});
  IntMat a3 = IntMat::FromRows({lattices::P48RootVector(0, 1, -1),
                                lattices::P48RootVector(1, 2, -1),
                                lattices::P48RootVector(2, 3, -1)});
  IntMat d4 = IntMat::FromRows(
      {lattices::P48RootVector(0, 1, -1), lattices::P48RootVector(1, 2, -1),
       lattices::P48RootVector(2, 3, -1), lattices::P48RootVector(2, 3, +1)});

  // delta^2 for l = 47, 46, 45, 44 (see the paper / design notes).
  Factored d47 = Factored::PrimePower(5, 47); // 35^47 = 5^47 7^47
  d47 *= Factored::PrimePower(7, 47);
  d47 /= Factored::PrimePower(2, 140);
  d47 /= Factored::PrimePower(3, 48);

  Factored d46 = Factored::PrimePower(13, 46);
  d46 /= Factored::PrimePower(3, 93);

  Factored d45 = Factored::PrimePower(17, 45);
  d45 /= Factored::PrimePower(2, 88);
  d45 /= Factored::PrimePower(3, 48);

  Factored d44 = Factored::PrimePower(17, 44);
  d44 /= Factored::PrimePower(2, 86);
  d44 /= Factored::PrimePower(3, 48);

  return {
      MakeSection(p48, a1, 2, Rat(1, 6), Rat(6), d47, p48.name + "-dim47"),
      MakeSection(p48, a2, 3, Rat(2, 9), Rat(27), d46, p48.name + "-dim46"),
      MakeSection(p48, a3, 4, Rat(1, 3), Rat(108), d45, p48.name + "-dim45"),
      MakeSection(p48, d4, 4, Rat(1, 3), Rat(324), d44, p48.name + "-dim44"),
  };
}

} // namespace antipode::core
