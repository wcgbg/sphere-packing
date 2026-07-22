load("@rules_cc//cc:defs.bzl", "cc_binary", "cc_library", "cc_test")

# L2 (lattices): codes and ambient lattices (Golay -> Leech, ternary -> P48;
# gamma72 and P48n/m land here in M5/M5b). May depend on base and linalg;
# visible to core, search and cli.
package(default_visibility = [
    "//antipode/cli:__pkg__",
    "//antipode/core:__pkg__",
    "//antipode/search:__pkg__",
])

cc_library(
    name = "golay",
    srcs = ["golay.cc"],
    hdrs = ["golay.h"],
)

cc_test(
    name = "golay_test",
    srcs = ["golay_test.cc"],
    deps = [
        ":golay",
        "@googletest//:gtest_main",
    ],
)

cc_library(
    name = "ternary_codes",
    srcs = ["ternary_codes.cc"],
    hdrs = ["ternary_codes.h"],
    deps = ["@abseil-cpp//absl/log:check"],
)

cc_test(
    name = "ternary_codes_test",
    srcs = ["ternary_codes_test.cc"],
    deps = [
        ":ternary_codes",
        "@googletest//:gtest_main",
    ],
)

cc_library(
    name = "leech",
    srcs = ["leech.cc"],
    hdrs = ["leech.h"],
    deps = [
        ":golay",
        "//antipode/base:exact",
        "//antipode/linalg",
        "//antipode/linalg:lattice_ops",
        "@abseil-cpp//absl/log:check",
    ],
)

cc_test(
    name = "leech_test",
    srcs = ["leech_test.cc"],
    deps = [
        ":leech",
        "//antipode/base:exact",
        "//antipode/linalg",
        "//antipode/linalg:lattice_ops",
        "@googletest//:gtest_main",
    ],
)

cc_library(
    name = "p48pq",
    srcs = ["p48pq.cc"],
    hdrs = ["p48pq.h"],
    deps = [
        ":ternary_codes",
        "//antipode/base:exact",
        "//antipode/linalg",
        "//antipode/linalg:lattice_ops",
        "@abseil-cpp//absl/log:check",
    ],
)

cc_test(
    name = "p48pq_test",
    srcs = ["p48pq_test.cc"],
    deps = [
        ":p48pq",
        ":ternary_codes",
        "//antipode/base:exact",
        "//antipode/linalg",
        "//antipode/linalg:lattice_ops",
        "@googletest//:gtest_main",
    ],
)

cc_test(
    name = "p48pq_prove_test",
    srcs = ["p48pq_prove_test.cc"],
    tags = ["manual"],  # slow dim-48 shortest-vector search; run explicitly
    deps = [
        ":p48pq",
        ":ternary_codes",
        "@googletest//:gtest_main",
    ],
)

cc_library(
    name = "p48nm",
    srcs = ["p48nm.cc"],
    hdrs = ["p48nm.h"],
    deps = [
        "//antipode/base:exact",
        "//antipode/linalg",
        "@abseil-cpp//absl/log:check",
    ],
)

cc_test(
    name = "p48nm_test",
    srcs = ["p48nm_test.cc"],
    deps = [
        ":p48nm",
        "//antipode/base:exact",
        "//antipode/linalg",
        "//antipode/linalg:lattice_ops",
        "@googletest//:gtest_main",
    ],
)

cc_test(
    name = "p48nm_probe_test",
    srcs = ["p48nm_probe_test.cc"],
    tags = ["manual"],  # large-budget dim-48 short-vector probes; run explicitly
    deps = [
        ":p48nm",
        "//antipode/base:exact",
        "//antipode/linalg:lattice_ops",
        "@googletest//:gtest_main",
    ],
)

cc_library(
    name = "ambients",
    srcs = ["ambients.cc"],
    hdrs = ["ambients.h"],
    deps = [
        ":leech",
        ":p48nm",
        ":p48pq",
        ":ternary_codes",
        "//antipode/base:exact",
        "@abseil-cpp//absl/log",
        "@abseil-cpp//absl/log:check",
    ],
)
