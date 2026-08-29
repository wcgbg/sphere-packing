load("@protobuf//bazel:cc_proto_library.bzl", "cc_proto_library")
load("@protobuf//bazel:proto_library.bzl", "proto_library")
load("@rules_cc//cc:defs.bzl", "cc_library", "cc_test")

# L3 (core): the Theorem-1 construction verifier, section realization, the
# published-packing builders, and certificates. May depend on base, linalg
# and lattices; visible to search and cli.
package(default_visibility = ["//sphere_packing:search_and_cli"])

cc_library(
    name = "packing",
    srcs = ["packing.cc"],
    hdrs = ["packing.h"],
    deps = [
        "//sphere_packing/base:exact",
        "//sphere_packing/linalg",
        "//sphere_packing/linalg:lattice_ops",
        "@abseil-cpp//absl/log:check",
    ],
)

cc_test(
    name = "packing_test",
    srcs = ["packing_test.cc"],
    deps = [
        ":leech_packings",
        ":packing",
        "//sphere_packing/base:exact",
        "@googletest//:gtest_main",
    ],
)

cc_library(
    name = "realize_section",
    srcs = ["realize_section.cc"],
    hdrs = ["realize_section.h"],
    deps = [
        "//sphere_packing/base:exact",
        "//sphere_packing/linalg",
        "//sphere_packing/linalg:saturation",
        "@abseil-cpp//absl/log:check",
    ],
)

cc_test(
    name = "realize_section_test",
    srcs = ["realize_section_test.cc"],
    deps = [
        ":realize_section",
        "//sphere_packing/base:exact",
        "//sphere_packing/lattices:leech",
        "//sphere_packing/linalg",
        "@googletest//:gtest_main",
    ],
)

cc_library(
    name = "section_spec",
    srcs = ["section_spec.cc"],
    hdrs = ["section_spec.h"],
    deps = [
        ":packing",
        "//sphere_packing/base:exact",
        "//sphere_packing/linalg",
        "@abseil-cpp//absl/log:check",
    ],
)

cc_library(
    name = "leech_packings",
    srcs = ["leech_packings.cc"],
    hdrs = ["leech_packings.h"],
    deps = [
        ":packing",
        "//sphere_packing/base:exact",
        "//sphere_packing/lattices:leech",
    ],
)

cc_library(
    name = "cs96_sections",
    srcs = ["cs96_sections.cc"],
    hdrs = ["cs96_sections.h"],
    deps = [
        ":packing",
        ":section_spec",
        "//sphere_packing/base:exact",
        "//sphere_packing/lattices:p48pq",
        "//sphere_packing/linalg",
        "@abseil-cpp//absl/log:check",
    ],
)

cc_library(
    name = "chlww25_sections",
    srcs = ["chlww25_sections.cc"],
    hdrs = ["chlww25_sections.h"],
    deps = [
        ":packing",
        ":realize_section",
        ":section_spec",
        "//sphere_packing/base:exact",
        "//sphere_packing/lattices:leech",
        "//sphere_packing/lattices:p48pq",
        "//sphere_packing/linalg",
        "@abseil-cpp//absl/log:check",
    ],
)

cc_library(
    name = "cs82_cor8",
    srcs = ["cs82_cor8.cc"],
    hdrs = ["cs82_cor8.h"],
    deps = [
        ":packing",
        ":section_spec",
        "//sphere_packing/base:exact",
        "//sphere_packing/lattices:p48pq",
        "//sphere_packing/lattices:ternary_codes",
        "//sphere_packing/linalg",
        "@abseil-cpp//absl/log:check",
    ],
)

cc_library(
    name = "chain_sections",
    srcs = ["chain_sections.cc"],
    hdrs = ["chain_sections.h"],
    deps = [
        ":packing",
        ":realize_section",
        ":section_spec",
        "//sphere_packing/base:exact",
        "//sphere_packing/lattices:p48nm",
        "//sphere_packing/lattices:p48pq",
        "//sphere_packing/lattices:ternary_codes",
        "//sphere_packing/linalg",
        "//sphere_packing/linalg:lattice_ops",
        "@abseil-cpp//absl/log",
        "@abseil-cpp//absl/log:check",
    ],
)

cc_test(
    name = "chain_targets_test",
    srcs = ["chain_targets_test.cc"],
    deps = [
        ":chain_sections",
        "//sphere_packing/base:exact",
        "//sphere_packing/base:published_records",
        "//sphere_packing/linalg",
        "//sphere_packing/linalg:lattice_ops",
        "@googletest//:gtest_main",
    ],
)

cc_test(
    name = "chain_sections_test",
    # Builds P48p (~30 s of BKZ) plus four deep-section BuildPackings.
    timeout = "moderate",
    srcs = ["chain_sections_test.cc"],
    deps = [
        ":chain_sections",
        ":packing",
        "//sphere_packing/base:exact",
        "//sphere_packing/lattices:p48nm",
        "//sphere_packing/lattices:p48pq",
        "//sphere_packing/lattices:ternary_codes",
        "//sphere_packing/linalg",
        "@googletest//:gtest_main",
    ],
)

cc_test(
    name = "cs82_cor8_targets_test",
    srcs = ["cs82_cor8_targets_test.cc"],
    deps = [
        ":cs82_cor8",
        "//sphere_packing/base:exact",
        "//sphere_packing/base:published_records",
        "//sphere_packing/linalg",
        "//sphere_packing/linalg:lattice_ops",
        "@googletest//:gtest_main",
    ],
)

cc_test(
    name = "cs82_cor8_slow_test",
    timeout = "long",
    srcs = ["cs82_cor8_slow_test.cc"],
    tags = ["manual"],
    deps = [
        ":cs82_cor8",
        ":packing",
        ":realize_section",
        ":section_spec",
        "//sphere_packing/base:exact",
        "//sphere_packing/lattices:p48pq",
        "//sphere_packing/lattices:ternary_codes",
        "//sphere_packing/linalg",
        "//sphere_packing/linalg:lattice_ops",
        "@googletest//:gtest_main",
    ],
)

cc_test(
    name = "cs82_cor8_sections_test",
    srcs = ["cs82_cor8_sections_test.cc"],
    deps = [
        ":cs82_cor8",
        ":packing",
        "//sphere_packing/base:exact",
        "//sphere_packing/lattices:p48pq",
        "//sphere_packing/lattices:ternary_codes",
        "@googletest//:gtest_main",
    ],
)

cc_test(
    name = "cs96_sections_test",
    srcs = ["cs96_sections_test.cc"],
    deps = [
        ":cs96_sections",
        ":packing",
        "//sphere_packing/base:exact",
        "//sphere_packing/lattices:p48pq",
        "//sphere_packing/lattices:ternary_codes",
        "@googletest//:gtest_main",
    ],
)

cc_test(
    name = "chlww25_sections_test",
    srcs = ["chlww25_sections_test.cc"],
    deps = [
        ":chlww25_sections",
        ":packing",
        "//sphere_packing/base:exact",
        "//sphere_packing/lattices:p48pq",
        "//sphere_packing/lattices:ternary_codes",
        "@googletest//:gtest_main",
    ],
)

proto_library(
    name = "certificate_proto",
    srcs = ["certificate.proto"],
    # cli-only: search/shell_pool used to reach this for one hash function,
    # dragging protobuf into every binary. Make that unrepresentable.
    visibility = ["//sphere_packing:cli_only"],
)

cc_proto_library(
    name = "certificate_cc_proto",
    # cli-only: search/shell_pool used to reach this for one hash function,
    # dragging protobuf into every binary. Make that unrepresentable.
    visibility = ["//sphere_packing:cli_only"],
    deps = [":certificate_proto"],
)

cc_library(
    name = "certificate",
    srcs = ["certificate.cc"],
    hdrs = ["certificate.h"],
    # cli-only: search/shell_pool used to reach this for one hash function,
    # dragging protobuf into every binary. Make that unrepresentable.
    visibility = ["//sphere_packing:cli_only"],
    deps = [
        ":certificate_cc_proto",
        ":packing",
        ":section_spec",
        "//sphere_packing/base:exact",
        "//sphere_packing/base:published_records",
        "//sphere_packing/lattices:ambients",
        "//sphere_packing/linalg",
        "@abseil-cpp//absl/log",
        "@abseil-cpp//absl/log:check",
        "@protobuf",
    ],
)

cc_test(
    name = "certificate_test",
    srcs = ["certificate_test.cc"],
    deps = [
        ":certificate",
        ":leech_packings",
        ":packing",
        ":section_spec",
        "//sphere_packing/base:exact",
        "//sphere_packing/lattices:leech",
        "@googletest//:gtest_main",
    ],
)
