// Exact contact counting over the complete Leech minimal shell: V20/V22
// cross-checks against the published base-sphere neighbour counts, the
// packed-pool sweep path, and the s = 1 zero-fiber rule.
#include "sphere_packing/search/contacts.h"

#include "sphere_packing/base/exact.h"
#include "sphere_packing/base/published_records.h"
#include "sphere_packing/core/leech_packings.h"
#include "sphere_packing/lattices/ambients.h"
#include "sphere_packing/lattices/leech.h"
#include "sphere_packing/search/shell_pool.h"

#include "gtest/gtest.h"

#include <vector>

namespace antipode::search {
namespace {

ContactJob JobFor(const core::PackingSpec &c) {
  return MakeContactJob(c.k_basis, c.scale, c.s_points, c.mu, c.beta);
}

// Every nonzero S-point of V20 and V22 sits at norm exactly beta, so the
// translate-0 contact count is the published base-sphere neighbour count of
// each packing: 15360 for V20, 41472 for V22. The max over translates may only
// be larger.
//
// These two literals are the published values; until core/packing dropped its
// own kissing path they were also cross-checked against it, and this test
// compared the two implementations. It is now the sole check on them, so the
// numbers are written out rather than read from a PackingSpec field.
TEST(Contacts, V20V22TranslateZeroCounts) {
  const core::PackingSpec v20 = core::MakeV20();
  const core::PackingSpec v22 = core::MakeV22();
  std::vector<ContactJob> jobs{JobFor(v20), JobFor(v22)};
  ScanMinimalVectors(lattices::LeechMinimalVectors(), jobs);

  EXPECT_EQ(PerTranslateContacts(jobs[0])[0], 15360);
  EXPECT_EQ(PerTranslateContacts(jobs[1])[0], 41472);
  EXPECT_GE(PackingKissingNumber(jobs[0]), 15360);
  EXPECT_GE(PackingKissingNumber(jobs[1]), 41472);
}

// The packed-pool sweep (the path section_search_main --kissing and
// verify_main --check_kissing take) must agree with the IntVec sweep.
TEST(Contacts, PoolShellSweepMatchesVectorSweep) {
  const lattices::Ambient &amb = lattices::GetAmbient("Leech");
  ShellPoolOptions popts;
  popts.shell_norms = {4}; // the complete minimal shell only
  const ShellPool pool = BuildShellPool(amb, popts);

  std::vector<ContactJob> jobs{JobFor(core::MakeV20())};
  ScanMinimalShell(pool, amb.num_minimal_vectors, jobs);
  EXPECT_EQ(PerTranslateContacts(jobs[0])[0], 15360);
}

// s = 1 (beta = 0): the packing is the bare complement section L, and every
// sphere touches exactly the zero-fiber minimal vectors. With K spanned by
// one Leech minimal vector, L = Lambda cap v^perp is the shortened Leech
// lattice Lambda_23, whose kissing number 93150 is itself the tabulated
// dim-23 record.
TEST(Contacts, BareSectionCountsZeroFiber) {
  const std::vector<IntVec> &mins = lattices::LeechMinimalVectors();
  const IntMat k_basis = IntMat::FromRows({mins[0]});
  const std::vector<RatVec> origin_only{RatVec(lattices::kLeechDim)};

  std::vector<ContactJob> jobs{
      MakeContactJob(k_basis, Int(8), origin_only, Rat(4), Rat(0))};
  ScanMinimalVectors(mins, jobs);

  const std::vector<long> per_translate = PerTranslateContacts(jobs[0]);
  ASSERT_EQ(per_translate.size(), 1u);
  EXPECT_EQ(per_translate[0], 93150);
  EXPECT_EQ(PackingKissingNumber(jobs[0]), 93150);
  EXPECT_EQ(base::RecordKissing(23), 93150);
}

} // namespace
} // namespace antipode::search
