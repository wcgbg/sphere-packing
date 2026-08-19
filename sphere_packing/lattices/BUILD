load("@rules_cc//cc:defs.bzl", "cc_library", "cc_test")

# L2 (lattices): codes and ambient lattices (Golay -> Leech, ternary -> P48;
# gamma72 and P48n/m land here in M5/M5b). May depend on base and linalg;
# visible to core, search and cli.
package(default_visibility = ["//sphere_packing:core_and_search_and_up"])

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
        "//sphere_packing/base:exact",
        "//sphere_packing/linalg",
        "//sphere_packing/linalg:lattice_ops",
        "@abseil-cpp//absl/log:check",
    ],
)

cc_test(
    name = "leech_test",
    srcs = ["leech_test.cc"],
    deps = [
        ":leech",
        "//sphere_packing/base:exact",
        "//sphere_packing/linalg",
        "//sphere_packing/linalg:lattice_ops",
        "@googletest//:gtest_main",
    ],
)

cc_library(
    name = "p48pq",
    srcs = ["p48pq.cc"],
    hdrs = ["p48pq.h"],
    deps = [
        ":ternary_codes",
        "//sphere_packing/base:exact",
        "//sphere_packing/linalg",
        "//sphere_packing/linalg:lattice_ops",
        "@abseil-cpp//absl/log:check",
    ],
)

cc_test(
    name = "p48pq_test",
    srcs = ["p48pq_test.cc"],
    deps = [
        ":p48pq",
        ":ternary_codes",
        "//sphere_packing/base:exact",
        "//sphere_packing/linalg",
        "//sphere_packing/linalg:lattice_ops",
        "@googletest//:gtest_main",
    ],
)

cc_test(
    name = "p48pq_prove_test",
    # The dim-48 shortest-vector search runs well past the 300 s default that a
    # timeout-less cc_test inherits; it timed out under it.
    timeout = "eternal",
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
        "//sphere_packing/base:exact",
        "//sphere_packing/linalg",
        "@abseil-cpp//absl/log:check",
    ],
)

cc_test(
    name = "p48nm_test",
    srcs = ["p48nm_test.cc"],
    deps = [
        ":p48nm",
        "//sphere_packing/base:exact",
        "//sphere_packing/linalg",
        "//sphere_packing/linalg:lattice_ops",
        "@googletest//:gtest_main",
    ],
)

cc_test(
    name = "p48nm_probe_test",
    # Two BKZ-40 probes at ~290 s: inside the 300 s default only by luck.
    timeout = "long",
    srcs = ["p48nm_probe_test.cc"],
    tags = ["manual"],  # large-budget dim-48 short-vector probes; run explicitly
    deps = [
        ":p48nm",
        "//sphere_packing/base:exact",
        "//sphere_packing/linalg:lattice_ops",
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
        "//sphere_packing/base:exact",
        "//sphere_packing/linalg",
        "@abseil-cpp//absl/log",
        "@abseil-cpp//absl/log:check",
    ],
)

cc_test(
    name = "ambients_test",
    srcs = ["ambients_test.cc"],
    deps = [
        ":ambients",
        "//sphere_packing/base:exact",
        "@googletest//:gtest_main",
    ],
)

cc_test(
    name = "ambients_p48_test",
    # Four P48 ambients at minutes of BKZ each.
    timeout = "long",
    srcs = ["ambients_p48_test.cc"],
    tags = ["manual"],  # builds all four P48 ambients; run explicitly
    deps = [
        ":ambients",
        "//sphere_packing/base:exact",
        "@googletest//:gtest_main",
    ],
)
