#include "sphere_packing/core/leech_packings.h"

#include "sphere_packing/lattices/leech.h"

#include <initializer_list>

namespace antipode::core {

namespace {

// Length-24 integer row supported on the first coordinates.
IntVec Row24(std::initializer_list<long> head) {
  IntVec v(lattices::kLeechDim);
  long i = 0;
  for (long x : head)
    v.Set(i++, x);
  return v;
}

RatVec RatRow24(std::initializer_list<Rat> head) {
  RatVec v(lattices::kLeechDim);
  long i = 0;
  for (const Rat &x : head)
    v.Set(i++, x);
  return v;
}

} // namespace

PackingSpec MakeV20() {
  PackingSpec c;
  c.name = "V20";
  c.lambda_basis = lattices::LeechBasis();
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
  c.expected_delta2 = Factored::PrimePower(7, 20); // 7^20 / 2^62
  c.expected_delta2 /= Factored::PrimePower(2, 62);
  return c;
}

PackingSpec MakeV22() {
  PackingSpec c;
  c.name = "V22";
  c.lambda_basis = lattices::LeechBasis();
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
  c.expected_delta2 = Factored::PrimePower(11, 22); // 11^22 / (2^46 3^21)
  c.expected_delta2 /= Factored::PrimePower(2, 46);
  c.expected_delta2 /= Factored::PrimePower(3, 21);
  return c;
}

} // namespace antipode::core
