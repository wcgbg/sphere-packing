load("@rules_cc//cc:defs.bzl", "cc_library", "cc_test")

# L1 (linalg): exact linear algebra and lattice reduction/enumeration.
# May depend on base only; visible to the layers above it.
package(default_visibility = ["//sphere_packing:lattices_and_up"])

cc_library(
    name = "linalg",
    srcs = ["linalg.cc"],
    hdrs = ["linalg.h"],
    deps = [
        "//sphere_packing/base:exact",
        "@abseil-cpp//absl/log:check",
    ],
)

cc_test(
    name = "linalg_test",
    srcs = ["linalg_test.cc"],
    deps = [
        ":linalg",
        "@googletest//:gtest_main",
    ],
)

cc_library(
    name = "lattice_ops",
    srcs = ["lattice_ops.cc"],
    hdrs = ["lattice_ops.h"],
    deps = [
        ":linalg",
        "//sphere_packing/base:exact",
        "@abseil-cpp//absl/log:check",
        "@com_github_fplll_fplll//:fplll",
    ],
)

cc_test(
    name = "lattice_ops_test",
    srcs = ["lattice_ops_test.cc"],
    deps = [
        ":lattice_ops",
        ":linalg",
        "@googletest//:gtest_main",
    ],
)

cc_library(
    name = "saturation",
    srcs = ["saturation.cc"],
    hdrs = ["saturation.h"],
    deps = [
        ":lattice_ops",
        ":linalg",
        "//sphere_packing/base:exact",
        "@abseil-cpp//absl/log:check",
    ],
)

cc_test(
    name = "saturation_test",
    srcs = ["saturation_test.cc"],
    deps = [
        ":linalg",
        ":saturation",
        "//sphere_packing/base:exact",
        "@googletest//:gtest_main",
    ],
)
