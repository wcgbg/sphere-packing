#include "sphere_packing/cli/logging.h"

#include "absl/log/globals.h"
#include "absl/log/initialize.h"
#include "absl/log/log.h"
#include "absl/log/log_entry.h"
#include "absl/log/log_sink.h"
#include "absl/log/log_sink_registry.h"

#include <cstdlib>
#include <ctime>
#include <filesystem>
#include <format>
#include <fstream>
#include <memory>
#include <mutex>
#include <string>
#include <unistd.h>
#include <utility>

namespace antipode::cli {

// Appends every message to one file, glog-prefixed like the stderr lines.
// Send() is called synchronously from every logging thread and must be
// thread-safe, hence the mutex; the flush per message is cheap at this log
// volume and keeps the tail through a FATAL / CHECK abort (FATAL reaches the
// sinks before the process dies).
class ScopedLogging::FileSink : public absl::LogSink {
public:
  explicit FileSink(const std::string &path)
      : out_(path, std::ios::out | std::ios::app) {}
  bool ok() const { return out_.good(); }
  void Send(const absl::LogEntry &entry) override {
    const std::lock_guard<std::mutex> lock(mu_);
    out_ << entry.text_message_with_prefix_and_newline();
    out_.flush();
  }

private:
  std::mutex mu_;
  std::ofstream out_;
};

ScopedLogging::ScopedLogging(const char *argv0) {
  absl::InitializeLog();
  absl::SetStderrThreshold(absl::LogSeverityAtLeast::kInfo);

  const char *tmpdir = std::getenv("TMPDIR");
  const std::filesystem::path dir =
      (tmpdir != nullptr && *tmpdir != '\0') ? tmpdir : "/tmp";
  const std::time_t now = std::time(nullptr);
  std::tm tm;
  localtime_r(&now, &tm);
  char stamp[32];
  std::strftime(stamp, sizeof(stamp), "%Y%m%d-%H%M%S", &tm);
  const std::filesystem::path path =
      dir / std::format("{}.{}.{}.log",
                        std::filesystem::path(argv0).filename().string(), stamp,
                        getpid());

  auto sink = std::make_unique<FileSink>(path.string());
  if (!sink->ok()) {
    LOG(WARNING) << "cannot open " << path.string()
                 << "; logging to stderr only";
    return;
  }
  sink_ = std::move(sink);
  path_ = path.string();
  absl::AddLogSink(sink_.get());
  LOG(INFO) << "logging to " << path_;
}

ScopedLogging::~ScopedLogging() {
  // RemoveLogSink blocks until in-flight Send() calls have drained, so
  // destroying the sink right after is safe.
  if (sink_ != nullptr)
    absl::RemoveLogSink(sink_.get());
}

} // namespace antipode::cli
