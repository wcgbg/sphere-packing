#include "sphere_packing/cli/logging.h"

#include "absl/log/log.h"
#include "absl/log/log_sink_registry.h"
#include "gtest/gtest.h"

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>

namespace antipode::cli {
namespace {

TEST(Logging, WritesFileInTmpdirWhileAlive) {
  // Pin the log dir to the per-test temp dir (bazel usually sets TMPDIR to it
  // already; TEST_TMPDIR is always set and always writable in the sandbox).
  if (const char *test_tmpdir = std::getenv("TEST_TMPDIR"))
    setenv("TMPDIR", test_tmpdir, /*overwrite=*/1);

  std::string path;
  {
    const ScopedLogging logging("logging_test");
    path = logging.path();
    ASSERT_FALSE(path.empty());
    EXPECT_TRUE(std::filesystem::path(path).filename().string().starts_with(
        "logging_test."));

    LOG(INFO) << "marker-info-7739";
    LOG(WARNING) << "marker-warn-7739";
    absl::FlushLogSinks();
  }
  LOG(INFO) << "marker-after-7739"; // sink unregistered: stderr only

  std::ifstream in(path);
  ASSERT_TRUE(in.good()) << path;
  std::stringstream ss;
  ss << in.rdbuf();
  const std::string contents = ss.str();
  // The file opens with the constructor's own "logging to" line, glog-prefixed.
  EXPECT_TRUE(contents.starts_with("I")) << contents;
  EXPECT_NE(contents.find("logging to"), std::string::npos);
  EXPECT_NE(contents.find("marker-info-7739"), std::string::npos);
  EXPECT_NE(contents.find("\nW"), std::string::npos);
  EXPECT_NE(contents.find("marker-warn-7739"), std::string::npos);
  EXPECT_EQ(contents.find("marker-after-7739"), std::string::npos);
}

} // namespace
} // namespace antipode::cli
