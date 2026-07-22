load("@rules_cc//cc:defs.bzl", "cc_test")

# Curated dense-lattice section targets (Gram-block files) fed to
# cli/realize_gram_main via --target: the Conway-Sloane 1982 Cor. 8
# complements of P48 (the dim 39-43 record sections) and the SA-found
# dim-43 record-beating section. Data only + a validation test.
package(default_visibility = ["//visibility:public"])

exports_files(glob([
    "p48/*.grams.txt",
]))

cc_test(
    name = "targets_test",
    srcs = ["targets_test.cc"],
    data = glob([
        "p48/*.grams.txt",
    ]),
    deps = [
        "//antipode/base:exact",
        "//antipode/linalg",
        "//antipode/linalg:lattice_ops",
        "@googletest//:gtest_main",
    ],
)
