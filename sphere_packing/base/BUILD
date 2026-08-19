load("@rules_cc//cc:defs.bzl", "cc_library", "cc_test")

# L0 (base): fundamental exact-arithmetic types and the records table.
# Visible to the whole antipode tree; depends on nothing above it.
package(default_visibility = ["//sphere_packing:linalg_and_up"])

cc_library(
    name = "exact",
    srcs = ["exact.cc"],
    hdrs = ["exact.h"],
    deps = [
        "@abseil-cpp//absl/log:check",
        "@flint",
        "@gmp",  # gmp.h before flint headers: mpz interop for the fplll boundary
    ],
)

cc_test(
    name = "exact_test",
    srcs = ["exact_test.cc"],
    deps = [
        ":exact",
        "@googletest//:gtest_main",
    ],
)

cc_library(
    name = "published_records",
    srcs = ["published_records.cc"],
    hdrs = ["published_records.h"],
    deps = [":exact"],
)

cc_test(
    name = "published_records_test",
    srcs = ["published_records_test.cc"],
    deps = [
        ":exact",
        ":published_records",
        "@googletest//:gtest_main",
    ],
)

cc_test(
    name = "flint_smoke_test",
    srcs = ["flint_smoke_test.cc"],
    deps = [
        "@flint",
        "@gmp//:gmpxx",
        "@googletest//:gtest_main",
    ],
)
