load("@rules_cc//cc:defs.bzl", "cc_binary", "cc_library", "cc_test")

# L5 (cli): user-facing binaries. May depend on anything below; nothing
# depends on it.
package(default_visibility = ["//visibility:private"])

# Shared logging init: stderr at INFO+ plus a glog-style file sink in $TMPDIR
# (absl log ships no file sink of its own).
cc_library(
    name = "logging",
    srcs = ["logging.cc"],
    hdrs = ["logging.h"],
    deps = [
        "@abseil-cpp//absl/log",
        "@abseil-cpp//absl/log:globals",
        "@abseil-cpp//absl/log:initialize",
        "@abseil-cpp//absl/log:log_entry",
        "@abseil-cpp//absl/log:log_sink",
        "@abseil-cpp//absl/log:log_sink_registry",
    ],
)

cc_test(
    name = "logging_test",
    srcs = ["logging_test.cc"],
    deps = [
        ":logging",
        "@abseil-cpp//absl/log",
        "@abseil-cpp//absl/log:log_sink_registry",
        "@googletest//:gtest_main",
    ],
)

cc_binary(
    name = "describe_cert_main",
    srcs = ["describe_cert_main.cc"],
    malloc = "@mimalloc",
    deps = [
        ":logging",
        "//antipode/base:exact",
        "//antipode/base:prev_results",
        "//antipode/core:antipode",
        "//antipode/core:certificate",
        "//antipode/lattices:ambients",
        "//antipode/lattices:p48nm",
        "//antipode/linalg",
        "//antipode/linalg:lattice_ops",
        "@abseil-cpp//absl/log",
        "@abseil-cpp//absl/log:check",
    ],
)

cc_binary(
    name = "verify_main",
    srcs = ["verify_main.cc"],
    malloc = "@mimalloc",
    deps = [
        ":logging",
        "//antipode/core:certificate",
        "@abseil-cpp//absl/log",
    ],
)

cc_binary(
    name = "migrate_cert_main",
    srcs = ["migrate_cert_main.cc"],
    malloc = "@mimalloc",
    deps = [
        ":logging",
        "//antipode/core:certificate",
        "@abseil-cpp//absl/log",
        "@abseil-cpp//absl/log:check",
    ],
)
cc_binary(
    name = "realize_gram_main",
    srcs = ["realize_gram_main.cc"],
    malloc = "@mimalloc",
    deps = [
        ":logging",
        "//antipode/base:exact",
        "//antipode/base:prev_results",
        "//antipode/core:antipode",
        "//antipode/core:certificate",
        "//antipode/core:constructions",
        "//antipode/core:gram_search",
        "//antipode/lattices:ambients",
        "//antipode/linalg",
        "//antipode/linalg:lattice_ops",
        "//antipode/search:cluster_engine",
        "@abseil-cpp//absl/log",
        "@abseil-cpp//absl/log:check",
        "@gflags",
    ],
)

cc_binary(
    name = "kissing_scan_main",
    srcs = ["kissing_scan_main.cc"],
    malloc = "@mimalloc",
    deps = [
        ":logging",
        "//antipode/base:exact",
        "//antipode/core:certificate",
        "//antipode/lattices:ambients",
        "//antipode/lattices:leech",
        "//antipode/search:pools",
        "@abseil-cpp//absl/log",
        "@abseil-cpp//absl/log:check",
    ],
)

cc_binary(
    name = "sa_search_main",
    srcs = ["sa_search_main.cc"],
    malloc = "@mimalloc",
    deps = [
        ":logging",
        "//antipode/base:exact",
        "//antipode/base:prev_results",
        "//antipode/core:antipode",
        "//antipode/core:certificate",
        "//antipode/core:constructions",
        "//antipode/lattices:ambients",
        "//antipode/lattices:p48pq",
        "//antipode/linalg",
        "//antipode/search:cluster_engine",
        "//antipode/search:pools",
        "//antipode/search:sa_search",
        "@abseil-cpp//absl/log",
        "@abseil-cpp//absl/log:check",
        "@gflags",
    ],
)
