// Logging setup shared by the CLI binaries. absl log has no file sink of its
// own (only stderr), so this registers one, restoring the save-to-$TMPDIR
// behavior the binaries had under ng-log.
#pragma once

#include <memory>
#include <string>

namespace antipode::cli {

// Initializes absl logging for a CLI binary: every message at INFO and above
// goes to stderr and, for the lifetime of this object, is appended to
// ${TMPDIR:-/tmp}/<prog>.<yyyymmdd-hhmmss>.<pid>.log. The constructor
// registers the file sink (absl::AddLogSink), the destructor unregisters it
// (absl::RemoveLogSink). Create exactly one instance, at the top of main()
// (absl::InitializeLog must not run twice).
class ScopedLogging {
public:
  explicit ScopedLogging(const char *argv0);
  ~ScopedLogging();
  ScopedLogging(const ScopedLogging &) = delete;
  ScopedLogging &operator=(const ScopedLogging &) = delete;

  // Path of the log file, or "" if it could not be opened (stderr logging
  // still works; a warning has been logged).
  const std::string &path() const { return path_; }

private:
  class FileSink; // defined in logging.cc
  std::unique_ptr<FileSink> sink_;
  std::string path_;
};

} // namespace antipode::cli
