load("@rules_cc//cc:defs.bzl", "cc_library", "cc_test")

# L1 (linalg): exact linear algebra and lattice reduction/enumeration.
# May depend on base only; visible to the layers above it (and to the
# top-of-stack targets/ data-validation test, a consumer like cli).
package(default_visibility = [
    "//antipode/cli:__pkg__",
    "//antipode/core:__pkg__",
    "//antipode/lattices:__pkg__",
    "//antipode/search:__pkg__",
    "//antipode/targets:__pkg__",
])

cc_library(
    name = "linalg",
    srcs = ["linalg.cc"],
    hdrs = ["linalg.h"],
    deps = [
        "//antipode/base:exact",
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
        "//antipode/base:exact",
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
