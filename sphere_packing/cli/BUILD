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
    name = "cs82_cor8_main",
    srcs = ["cs82_cor8_main.cc"],
    malloc = "@mimalloc",
    deps = [
        ":logging",
        "//sphere_packing/base:exact",
        "//sphere_packing/core:certificate",
        "//sphere_packing/core:cs82_cor8",
        "//sphere_packing/core:packing",
        "//sphere_packing/lattices:ambients",
        "//sphere_packing/lattices:p48pq",
        "//sphere_packing/search:contacts",
        "//sphere_packing/search:shell_pool",
        "@abseil-cpp//absl/flags:flag",
        "@abseil-cpp//absl/flags:parse",
        "@abseil-cpp//absl/flags:usage",
        "@abseil-cpp//absl/log",
        "@abseil-cpp//absl/log:check",
    ],
)

cc_binary(
    name = "describe_cert_main",
    srcs = ["describe_cert_main.cc"],
    malloc = "@mimalloc",
    deps = [
        ":logging",
        "//sphere_packing/base:exact",
        "//sphere_packing/base:published_records",
        "//sphere_packing/core:certificate",
        "//sphere_packing/core:packing",
        "//sphere_packing/lattices:ambients",
        "//sphere_packing/lattices:p48nm",
        "//sphere_packing/linalg",
        "//sphere_packing/linalg:lattice_ops",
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
        "//sphere_packing/base:exact",
        "//sphere_packing/core:certificate",
        "//sphere_packing/lattices:ambients",
        "//sphere_packing/lattices:leech",
        "//sphere_packing/search:contacts",
        "//sphere_packing/search:shell_pool",
        "@abseil-cpp//absl/flags:flag",
        "@abseil-cpp//absl/flags:parse",
        "@abseil-cpp//absl/flags:usage",
        "@abseil-cpp//absl/log",
        "@abseil-cpp//absl/log:check",
    ],
)

cc_binary(
    name = "section_cluster_main",
    srcs = ["section_cluster_main.cc"],
    malloc = "@mimalloc",
    deps = [
        ":logging",
        "//sphere_packing/base:exact",
        "//sphere_packing/base:published_records",
        "//sphere_packing/core:certificate",
        "//sphere_packing/core:cs82_cor8",
        "//sphere_packing/core:packing",
        "//sphere_packing/core:realize_section",
        "//sphere_packing/core:section_spec",
        "//sphere_packing/lattices:ambients",
        "//sphere_packing/linalg",
        "//sphere_packing/linalg:lattice_ops",
        "//sphere_packing/search:cluster_engine",
        "@abseil-cpp//absl/flags:flag",
        "@abseil-cpp//absl/flags:parse",
        "@abseil-cpp//absl/flags:usage",
        "@abseil-cpp//absl/log",
        "@abseil-cpp//absl/log:check",
    ],
)

cc_binary(
    name = "kissing_scan_main",
    srcs = ["kissing_scan_main.cc"],
    malloc = "@mimalloc",
    deps = [
        ":logging",
        "//sphere_packing/base:exact",
        "//sphere_packing/core:certificate",
        "//sphere_packing/lattices:ambients",
        "//sphere_packing/lattices:leech",
        "//sphere_packing/search:contacts",
        "//sphere_packing/search:shell_pool",
        "@abseil-cpp//absl/flags:flag",
        "@abseil-cpp//absl/flags:parse",
        "@abseil-cpp//absl/flags:usage",
        "@abseil-cpp//absl/log",
        "@abseil-cpp//absl/log:check",
    ],
)

cc_binary(
    name = "section_search_main",
    srcs = ["section_search_main.cc"],
    malloc = "@mimalloc",
    deps = [
        ":logging",
        "//sphere_packing/base:exact",
        "//sphere_packing/base:published_records",
        "//sphere_packing/core:certificate",
        "//sphere_packing/core:chlww25_sections",
        "//sphere_packing/core:cs82_cor8",
        "//sphere_packing/core:cs96_sections",
        "//sphere_packing/core:leech_packings",
        "//sphere_packing/core:packing",
        "//sphere_packing/core:section_spec",
        "//sphere_packing/lattices:ambients",
        "//sphere_packing/lattices:p48pq",
        "//sphere_packing/linalg",
        "//sphere_packing/search:cluster_engine",
        "//sphere_packing/search:contacts",
        "//sphere_packing/search:section_search",
        "//sphere_packing/search:shell_pool",
        "@abseil-cpp//absl/flags:flag",
        "@abseil-cpp//absl/flags:parse",
        "@abseil-cpp//absl/flags:usage",
        "@abseil-cpp//absl/log",
        "@abseil-cpp//absl/log:check",
    ],
)

cc_binary(
    name = "build_pool_cache_main",
    srcs = ["build_pool_cache_main.cc"],
    malloc = "@mimalloc",
    deps = [
        ":logging",
        "//sphere_packing/base:exact",
        "//sphere_packing/lattices:ambients",
        "//sphere_packing/search:shell_pool",
        "@abseil-cpp//absl/flags:flag",
        "@abseil-cpp//absl/flags:parse",
        "@abseil-cpp//absl/flags:usage",
        "@abseil-cpp//absl/log",
        "@abseil-cpp//absl/log:check",
    ],
)
