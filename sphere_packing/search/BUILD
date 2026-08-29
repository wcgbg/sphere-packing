load("@rules_cc//cc:defs.bzl", "cc_library", "cc_test")

# L4 (search): the record-search machinery (delta^2 and kissing) -- cluster engine, section search,
# section realization, shell pools. Namespace antipode::search. May depend on
# base, linalg, lattices, core; visible only to cli.
package(default_visibility = ["//sphere_packing:cli_only"])

cc_library(
    name = "bounded_memo",
    hdrs = ["bounded_memo.h"],
)

cc_library(
    name = "cluster_engine",
    srcs = ["cluster_engine.cc"],
    hdrs = ["cluster_engine.h"],
    deps = [
        "//sphere_packing/base:exact",
        "//sphere_packing/linalg",
        "//sphere_packing/linalg:lattice_ops",
        "@abseil-cpp//absl/log:check",
    ],
)

cc_library(
    name = "simplex_score",
    srcs = ["simplex_score.cc"],
    hdrs = ["simplex_score.h"],
    deps = [
        "//sphere_packing/base:exact",
        "//sphere_packing/linalg",
        "//sphere_packing/linalg:lattice_ops",
        "@abseil-cpp//absl/log:check",
    ],
)

cc_test(
    name = "simplex_score_test",
    srcs = ["simplex_score_test.cc"],
    deps = [
        ":cluster_engine",
        ":simplex_score",
        "//sphere_packing/base:exact",
        "//sphere_packing/core:chlww25_sections",
        "//sphere_packing/core:leech_packings",
        "//sphere_packing/linalg",
        "@googletest//:gtest_main",
    ],
)

cc_library(
    name = "shell_pool",
    srcs = ["shell_pool.cc"],
    hdrs = ["shell_pool.h"],
    # BuildShellPool samples deeper shells on std::thread workers; pthread is needed
    # to link them on the Linux CI (a no-op on macOS, where libSystem provides
    # pthread).
    linkopts = ["-pthread"],
    deps = [
        "//sphere_packing/base:exact",
        "//sphere_packing/lattices:ambients",
        "//sphere_packing/lattices:leech",
        "//sphere_packing/linalg:lattice_ops",
        "@abseil-cpp//absl/log",
        "@abseil-cpp//absl/log:check",
        "@boost.iostreams//:boost.iostreams",
        "@boost.unordered//:boost.unordered",
    ],
)

cc_test(
    name = "shell_pool_test",
    srcs = ["shell_pool_test.cc"],
    deps = [
        ":shell_pool",
        "//sphere_packing/base:exact",
        "//sphere_packing/lattices:ambients",
        "@googletest//:gtest_main",
    ],
)

cc_library(
    name = "contacts",
    srcs = ["contacts.cc"],
    hdrs = ["contacts.h"],
    deps = [
        ":shell_pool",
        "//sphere_packing/base:exact",
        "@abseil-cpp//absl/log",
        "@abseil-cpp//absl/log:check",
    ],
)

cc_test(
    name = "contacts_test",
    srcs = ["contacts_test.cc"],
    deps = [
        ":contacts",
        ":shell_pool",
        "//sphere_packing/base:exact",
        "//sphere_packing/base:published_records",
        "//sphere_packing/core:leech_packings",
        "//sphere_packing/lattices:ambients",
        "//sphere_packing/lattices:leech",
        "@googletest//:gtest_main",
    ],
)

cc_library(
    name = "section_search",
    srcs = ["section_search.cc"],
    hdrs = ["section_search.h"],
    deps = [
        ":bounded_memo",
        ":cluster_engine",
        ":shell_pool",
        ":simplex_score",
        "//sphere_packing/base:exact",
        "//sphere_packing/base:published_records",
        "//sphere_packing/lattices:ambients",
        "//sphere_packing/linalg",
        "//sphere_packing/linalg:lattice_ops",
        "//sphere_packing/linalg:saturation",
        "@abseil-cpp//absl/log",
        "@abseil-cpp//absl/log:check",
    ],
)

cc_test(
    name = "section_search_test",
    srcs = ["section_search_test.cc"],
    deps = [
        ":cluster_engine",
        ":section_search",
        ":shell_pool",
        "//sphere_packing/base:exact",
        "//sphere_packing/base:published_records",
        "//sphere_packing/lattices:ambients",
        "//sphere_packing/lattices:leech",
        "//sphere_packing/linalg",
        "@googletest//:gtest_main",
    ],
)

cc_test(
    name = "cluster_engine_test",
    srcs = ["cluster_engine_test.cc"],
    deps = [
        ":cluster_engine",
        "//sphere_packing/base:exact",
        "//sphere_packing/core:chlww25_sections",
        "//sphere_packing/core:cs96_sections",
        "//sphere_packing/core:leech_packings",
        "//sphere_packing/core:packing",
        "//sphere_packing/lattices:p48pq",
        "//sphere_packing/lattices:ternary_codes",
        "//sphere_packing/linalg",
        "//sphere_packing/linalg:lattice_ops",
        "@googletest//:gtest_main",
    ],
)
