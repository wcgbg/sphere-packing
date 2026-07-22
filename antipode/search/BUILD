load("@rules_cc//cc:defs.bzl", "cc_binary", "cc_library", "cc_test")

# L4 (search): the record-search machinery -- cluster engine, SA search,
# section realization, pools. Namespace antipode::search. May depend on
# base, linalg, lattices, core; visible only to cli.
package(default_visibility = ["//antipode/cli:__pkg__"])

cc_library(
    name = "bounded_memo",
    hdrs = ["bounded_memo.h"],
)

cc_library(
    name = "cluster_engine",
    srcs = ["cluster_engine.cc"],
    hdrs = ["cluster_engine.h"],
    deps = [
        "//antipode/base:exact",
        "//antipode/linalg",
        "//antipode/linalg:lattice_ops",
        "@abseil-cpp//absl/log:check",
    ],
)

cc_library(
    name = "simplex_score",
    srcs = ["simplex_score.cc"],
    hdrs = ["simplex_score.h"],
    deps = [
        "//antipode/base:exact",
        "//antipode/linalg",
        "//antipode/linalg:lattice_ops",
        "@abseil-cpp//absl/log:check",
    ],
)

cc_test(
    name = "simplex_score_test",
    srcs = ["simplex_score_test.cc"],
    deps = [
        ":cluster_engine",
        ":simplex_score",
        "//antipode/base:exact",
        "//antipode/core:constructions",
        "//antipode/linalg",
        "@googletest//:gtest_main",
    ],
)

cc_library(
    name = "pools",
    srcs = ["pools.cc"],
    hdrs = ["pools.h"],
    # BuildPool samples deeper shells on std::thread workers; pthread is needed
    # to link them on the Linux CI (a no-op on macOS, where libSystem provides
    # pthread).
    linkopts = ["-pthread"],
    deps = [
        "//antipode/base:exact",
        "//antipode/core:certificate",
        "//antipode/lattices:ambients",
        "//antipode/lattices:leech",
        "//antipode/linalg:lattice_ops",
        "@abseil-cpp//absl/log",
        "@abseil-cpp//absl/log:check",
        "@boost.iostreams//:boost.iostreams",
        "@boost.unordered//:boost.unordered",
    ],
)

cc_test(
    name = "pools_test",
    srcs = ["pools_test.cc"],
    deps = [
        ":pools",
        "//antipode/base:exact",
        "@googletest//:gtest_main",
    ],
)

cc_library(
    name = "sa_search",
    srcs = ["sa_search.cc"],
    hdrs = ["sa_search.h"],
    deps = [
        ":bounded_memo",
        ":cluster_engine",
        ":pools",
        ":simplex_score",
        "//antipode/base:exact",
        "//antipode/base:prev_results",
        "//antipode/lattices:ambients",
        "//antipode/linalg",
        "//antipode/linalg:lattice_ops",
        "@abseil-cpp//absl/log",
        "@abseil-cpp//absl/log:check",
    ],
)

cc_test(
    name = "sa_search_test",
    srcs = ["sa_search_test.cc"],
    deps = [
        ":cluster_engine",
        ":pools",
        ":sa_search",
        "//antipode/base:exact",
        "//antipode/base:prev_results",
        "//antipode/core:constructions",
        "//antipode/lattices:ambients",
        "//antipode/lattices:leech",
        "//antipode/linalg",
        "@googletest//:gtest_main",
    ],
)

cc_test(
    name = "cluster_engine_test",
    srcs = ["cluster_engine_test.cc"],
    deps = [
        ":cluster_engine",
        "//antipode/base:exact",
        "//antipode/core:antipode",
        "//antipode/core:constructions",
        "//antipode/lattices:p48pq",
        "//antipode/lattices:ternary_codes",
        "//antipode/linalg",
        "//antipode/linalg:lattice_ops",
        "@googletest//:gtest_main",
    ],
)
