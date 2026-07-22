load("@protobuf//bazel:cc_proto_library.bzl", "cc_proto_library")
load("@protobuf//bazel:proto_library.bzl", "proto_library")
load("@rules_cc//cc:defs.bzl", "cc_library", "cc_test")

# L3 (core): the Theorem-1 construction verifier, section realization, the
# published-packing builders, and certificates. May depend on base, linalg
# and lattices; visible to search and cli.
package(default_visibility = [
    "//antipode/cli:__pkg__",
    "//antipode/search:__pkg__",
])

cc_library(
    name = "antipode",
    srcs = ["antipode.cc"],
    hdrs = ["antipode.h"],
    deps = [
        "//antipode/base:exact",
        "//antipode/linalg",
        "//antipode/linalg:lattice_ops",
        "@abseil-cpp//absl/log:check",
    ],
)

cc_test(
    name = "antipode_test",
    srcs = ["antipode_test.cc"],
    deps = [
        ":antipode",
        ":constructions",
        "//antipode/base:exact",
        "@googletest//:gtest_main",
    ],
)

cc_library(
    name = "gram_search",
    srcs = ["gram_search.cc"],
    hdrs = ["gram_search.h"],
    deps = [
        "//antipode/base:exact",
        "//antipode/linalg",
        "@abseil-cpp//absl/log:check",
    ],
)

cc_test(
    name = "gram_search_test",
    srcs = ["gram_search_test.cc"],
    deps = [
        ":gram_search",
        "//antipode/base:exact",
        "//antipode/lattices:leech",
        "//antipode/linalg",
        "@googletest//:gtest_main",
    ],
)

cc_library(
    name = "constructions",
    srcs = ["constructions.cc"],
    hdrs = ["constructions.h"],
    deps = [
        ":antipode",
        ":gram_search",
        "//antipode/base:exact",
        "//antipode/lattices:leech",
        "//antipode/lattices:p48pq",
        "//antipode/lattices:ternary_codes",
        "//antipode/linalg",
        "@abseil-cpp//absl/log",
        "@abseil-cpp//absl/log:check",
    ],
)

cc_test(
    name = "cor8_targets_test",
    srcs = ["cor8_targets_test.cc"],
    deps = [
        ":constructions",
        "//antipode/base:exact",
        "//antipode/base:prev_results",
        "//antipode/linalg",
        "//antipode/linalg:lattice_ops",
        "@googletest//:gtest_main",
    ],
)

cc_test(
    name = "cor8_deep_test",
    timeout = "long",
    srcs = ["cor8_deep_test.cc"],
    tags = ["manual"],
    deps = [
        ":antipode",
        ":constructions",
        ":gram_search",
        "//antipode/base:exact",
        "//antipode/lattices:p48pq",
        "//antipode/lattices:ternary_codes",
        "//antipode/linalg",
        "//antipode/linalg:lattice_ops",
        "@googletest//:gtest_main",
    ],
)

cc_test(
    name = "cor8_sections_test",
    srcs = ["cor8_sections_test.cc"],
    deps = [
        ":antipode",
        ":constructions",
        "//antipode/base:exact",
        "//antipode/lattices:p48pq",
        "//antipode/lattices:ternary_codes",
        "@googletest//:gtest_main",
    ],
)

cc_test(
    name = "sections_test",
    srcs = ["sections_test.cc"],
    deps = [
        ":antipode",
        ":constructions",
        "//antipode/base:exact",
        "//antipode/lattices:p48pq",
        "//antipode/lattices:ternary_codes",
        "@googletest//:gtest_main",
    ],
)

cc_test(
    name = "new_sections_test",
    srcs = ["new_sections_test.cc"],
    deps = [
        ":antipode",
        ":constructions",
        "//antipode/base:exact",
        "//antipode/lattices:p48pq",
        "//antipode/lattices:ternary_codes",
        "@googletest//:gtest_main",
    ],
)

proto_library(
    name = "certificate_proto",
    srcs = ["certificate.proto"],
)

cc_proto_library(
    name = "certificate_cc_proto",
    deps = [":certificate_proto"],
)

cc_library(
    name = "certificate",
    srcs = ["certificate.cc"],
    hdrs = ["certificate.h"],
    deps = [
        ":antipode",
        ":certificate_cc_proto",
        ":constructions",
        "//antipode/base:exact",
        "//antipode/base:prev_results",
        "//antipode/lattices:ambients",
        "//antipode/linalg",
        "@abseil-cpp//absl/log",
        "@abseil-cpp//absl/log:check",
        "@protobuf//:protobuf",
    ],
)

cc_test(
    name = "certificate_test",
    srcs = ["certificate_test.cc"],
    deps = [
        ":antipode",
        ":certificate",
        ":constructions",
        "//antipode/base:exact",
        "//antipode/lattices:leech",
        "@googletest//:gtest_main",
    ],
)
