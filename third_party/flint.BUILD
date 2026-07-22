# Bazel build file for FLINT 3.6.0 (https://flintlib.org), built from the
# release tarball via http_archive. This replaces the autotools build.
#
# Configure-generated files are reproduced without running configure:
#  * src/flint.h, src/gmpcompat.h, src/flint-mparam.h are derived from files
#    shipped in the tarball by the http_archive patch_cmds (see MODULE.bazel);
#    gmpcompat.h.in needs no substitutions on LP64, and the generic (no-asm)
#    flint-mparam.h is the one FLINT's own CMake build uses.
#  * src/flint-config.h (public) and src/config.h (internal) are hand-written,
#    injected by third_party/flint-generated-headers.patch. flint.h includes
#    config.h when BUILDING_FLINT is defined and flint-config.h otherwise.
#
# Portability: 64-bit LP64 little-endian targets — macOS arm64 and Ubuntu
# x86-64/aarch64. No m4 assembly pipeline, so FLINT's armv8/adx asm and the
# optional GMP mpn entry points are off (C fallbacks); @gmp itself does build
# real mpn assembly. fft_small compiles only on aarch64, where NEON is
# baseline — on x86-64 it would require AVX2, which is not baseline, so that
# module is skipped there exactly like an Ubuntu distro build of FLINT
# (flint-config.h keys FLINT_HAVE_FFT_SMALL on __ARM_NEON to match).

load("@rules_cc//cc:defs.bzl", "cc_library")

package(default_visibility = ["//visibility:public"])

# Declares the module-internal headers (src/*/impl.h and friends) so that
# compiling :flint's srcs may read them; carries no include paths of its own.
cc_library(
    name = "flint_internal_hdrs",
    hdrs = [
        # Repo-root shim created by the patch_cmds in MODULE.bazel; shields
        # FLINT's "longlong.h" includes from @gmp's same-named internal header.
        "longlong.h",
    ] + glob([
        "src/*.h",
        "src/*/*.h",
    ]),
    # The fq_*_templates/*.c files are textually #included (with T defined) by
    # the src/fq*/…_templates.c wrappers, never compiled standalone.
    textual_hdrs = glob(["src/*_templates/*.c"]),
    visibility = ["//visibility:private"],
)

cc_library(
    name = "flint",
    # One directory level deep, matching Makefile.in's HEADLESS_DIRS +
    # HEADER_DIRS: per-module test/, profile/ and tune/ subdirs sit two levels
    # deep and are skipped by the pattern itself; src/interfaces (NTL) and
    # src/python hold no *.c at this depth.
    srcs = glob(
        ["src/*/*.c"],
        exclude = [
            "src/test/*.c",  # top-level test harness
            "src/profile/*.c",  # top-level profiling harness
            "src/*_templates/*.c",  # textual includes, see above
            "src/fft_small/*.c",  # aarch64-only, added back below
        ],
    ) + select({
        "@platforms//cpu:arm64": glob(["src/fft_small/*.c"]),
        "//conditions:default": [],
    }),
    hdrs = glob(["src/*.h"]),
    implementation_deps = [":flint_internal_hdrs"],
    include_prefix = "flint",  # consumers keep #include <flint/fmpz.h>
    # FLINT sources include their own headers bare ("fmpz.h", "longlong.h").
    # This must live on :flint itself, not on :flint_internal_hdrs — a
    # target's own `includes` are searched before its deps' paths, and @gmp's
    # repo root also contains a longlong.h that would otherwise shadow ours.
    includes = ["src"],
    linkopts = [
        "-lpthread",
        "-lm",
    ],
    local_defines = ["BUILDING_FLINT"],
    strip_include_prefix = "src",
    deps = [
        "@gmp",
        "@mpfr",
    ],
)
