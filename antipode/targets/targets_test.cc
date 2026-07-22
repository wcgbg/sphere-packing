// Validate every committed target Gram file before any long realization run.
// For each file: parse the Gram-block, then assert it is symmetric, positive
// definite, even, has diagonal equal to the ambient minimal norm, has minimal
// norm exactly that (no shorter vector), and has the determinant this project
// expects. A transcription slip changes the determinant, so the det check is
// the load-bearing guard.
#include "antipode/base/exact.h"
#include "antipode/linalg/lattice_ops.h"
#include "antipode/linalg/linalg.h"

#include "gtest/gtest.h"

#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace antipode {
namespace {

struct Target {
  std::string rel; // repo-relative path
  long min = 0;    // expected minimal norm (= every diagonal entry)
  long det = 0;    // expected determinant
};

std::vector<Target> Targets() {
  return {
      // Cor. 8 complements (the dim 43..39 records; = Cor8ComplementGram).
      {"antipode/targets/p48/cor8_d5.grams.txt", 6, 972},
      {"antipode/targets/p48/cor8_d6.grams.txt", 6, 2916},
      {"antipode/targets/p48/cor8_d7.grams.txt", 6, 8748},
      {"antipode/targets/p48/cor8_s7.grams.txt", 6, 8748},
      {"antipode/targets/p48/cor8_s8.grams.txt", 6, 23328},
      {"antipode/targets/p48/cor8_s9.grams.txt", 6, 61236},
      // The SA-found dim-43 record-beating section (P48m-sa-dim43-1 k_basis).
      {"antipode/targets/p48/dim5_min6_det3072_kiss12.grams.txt", 6, 3072},
  };
}

// Resolves a repo-relative path in the bazel test runfiles (falls back to the
// path itself when run outside bazel).
std::string Runfiles(const std::string &rel) {
  const char *dir = std::getenv("TEST_SRCDIR");
  const char *ws = std::getenv("TEST_WORKSPACE");
  if (dir != nullptr && ws != nullptr)
    return std::string(dir) + "/" + ws + "/" + rel;
  return rel;
}

// Parses a single-block Gram file ("k" then k rows of k integers; '#'
// comments). Mirrors realize_gram_main's ReadTargetFile for one block.
IntMat ReadGram(const std::string &path) {
  std::ifstream in(path);
  EXPECT_TRUE(in.good()) << "cannot open " << path;
  std::vector<long> nums;
  std::string line;
  while (std::getline(in, line)) {
    const size_t hash = line.find('#');
    if (hash != std::string::npos)
      line.resize(hash);
    std::stringstream ss(line);
    long x = 0;
    while (ss >> x)
      nums.push_back(x);
  }
  if (nums.empty())
    return IntMat(0, 0);
  const long k = nums[0];
  EXPECT_EQ(static_cast<size_t>(1 + k * k), nums.size()) << path;
  IntMat g(k, k);
  size_t pos = 1;
  for (long i = 0; i < k; ++i)
    for (long j = 0; j < k; ++j)
      g.Set(i, j, nums[pos++]);
  return g;
}

// Leading principal minors all positive <=> positive definite (Sylvester).
bool PositiveDefinite(const IntMat &g) {
  const long n = g.Rows();
  for (long m = 1; m <= n; ++m) {
    IntMat sub(m, m);
    for (long i = 0; i < m; ++i)
      for (long j = 0; j < m; ++j)
        sub.Set(i, j, g(i, j));
    if (!(Det(sub) > Int(0)))
      return false;
  }
  return true;
}

TEST(Targets, AllFilesValid) {
  for (const Target &t : Targets()) {
    const IntMat g = ReadGram(Runfiles(t.rel));
    ASSERT_GT(g.Rows(), 0) << t.rel;
    const long n = g.Rows();

    for (long i = 0; i < n; ++i) {
      EXPECT_EQ(g(i, i), Int(t.min)) << t.rel << " diagonal " << i;
      for (long j = 0; j < n; ++j)
        EXPECT_EQ(g(i, j), g(j, i))
            << t.rel << " asymmetric at " << i << "," << j;
    }
    // Even is automatic once the diagonal is even (min 4 or 6); assert anyway.
    EXPECT_EQ(t.min % 2, 0) << t.rel;
    EXPECT_TRUE(PositiveDefinite(g)) << t.rel << " not positive definite";
    // Minimal norm is exactly t.min: no nonzero vector of norm <= min - 2
    // (even lattice), and the basis itself supplies a norm-min vector.
    EXPECT_TRUE(EnumerateGramVectors(g, Int(t.min - 2)).empty())
        << t.rel << " has a vector shorter than " << t.min;
    EXPECT_EQ(Det(g), Int(t.det)) << t.rel;
  }
}

} // namespace
} // namespace antipode
