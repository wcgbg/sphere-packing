# Bazel build file for fplll 5.5.0 (https://github.com/fplll/fplll), built from
# the release tarball via http_archive. This replaces the autotools build.
#
# Notes:
#  * QD (quad-double) support is disabled: the http_archive patch_cmds strips the
#    `#define FPLLL_WITH_QD 1` line from the checked-in fplll/fplll_config.h, so
#    all `#ifdef FPLLL_WITH_QD` code paths compile out and we don't need libqd.
#  * The parallel enumerator (enum-parallel/) uses std::thread + a hand-rolled
#    thread pool (no OpenMP), so it builds fine with plain clang on macOS.
#  * defs.h supplies empty-string fallbacks for FPLLL_DEFAULT_STRATEGY[_PATH],
#    so we don't need the autotools -D flags (we never load BKZ strategy files).

load("@rules_cc//cc:defs.bzl", "cc_library")

package(default_visibility = ["//visibility:public"])

# Some .cpp files are textually #included by other translation units rather than
# compiled standalone (matrix.cpp <- matrix.h; enumlib_dim.cpp <- the
# enumlib_dim.NN.cpp instantiations; svpcvp.cpp <- fplll.cpp; the pruner_*.cpp
# member-template definitions <- pruner.cpp). This is the full set of .cpp files
# that appear in an `#include "...cpp"` anywhere in the tree. Expose them as
# textual headers, and keep them out of srcs to avoid duplicate-symbol links.
_TEXTUAL_CPP = [
    "fplll/nr/matrix.cpp",
    "fplll/enum-parallel/enumlib_dim.cpp",
    "fplll/svpcvp.cpp",
    "fplll/pruner/pruner_cost.cpp",
    "fplll/pruner/pruner_optimize.cpp",
    "fplll/pruner/pruner_optimize_tc.cpp",
    "fplll/pruner/pruner_optimize_tp.cpp",
    "fplll/pruner/pruner_prob.cpp",
    "fplll/pruner/pruner_util.cpp",
]

cc_library(
    name = "fplll",
    srcs = glob(
        ["fplll/**/*.cpp"],
        exclude = [
            "fplll/main.cpp",  # `fplll` CLI tool
            "fplll/latticegen.cpp",  # `latticegen` CLI tool
            "fplll/llldiff.cpp",  # `llldiff` check tool
        ] + _TEXTUAL_CPP,
    ),
    hdrs = glob([
        "fplll/**/*.h",
        "fplll/**/*.inl",
        "fplll/**/*.hpp",
    ]),
    # fplll 5.5.0 is a C++11/14 codebase; its bundled io/json.hpp uses
    # std::allocator::construct/destroy, removed in C++20. Override the repo's
    # global -std=c++20 (target copts win the last -std) to build it as C++17.
    copts = ["-std=c++17"],
    # `<fplll/...>` angle includes resolve against the repo root; `"..."` quote
    # includes resolve same-directory (e.g. defs.h -> "fplll_config.h").
    includes = ["."],
    linkopts = ["-lpthread"],
    textual_hdrs = glob(["fplll/**/*.const"]) + _TEXTUAL_CPP,
    deps = [
        "@gmp//:gmp",
        "@mpfr//:mpfr",
    ],
)
