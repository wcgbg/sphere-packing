# Layer visibility for the whole tree. No build targets live here on purpose:
# a loose source file dropped into sphere_packing/ would silently join this
# package.
#
# Dependencies point strictly downward. `core` and `search` are parallel
# branches on `lattices`, not a stack:
#
#     base -> linalg -> lattices -+-- core   (L3a) --+-> cli
#                                 +-- search (L3b) --+
#
# Each group below is the exact set of packages allowed to depend on one layer.
# Every entry is an exact package path -- never "//sphere_packing/x/..." -- so a
# package added anywhere in the tree gets NO access until someone edits this
# file. That is the point: the old scheme had base/BUILD granting
# "//sphere_packing:__subpackages__", an open wildcard that would have handed a
# future subpackage the vocabulary layer without review.

package_group(
    name = "linalg_and_up",
    packages = [
        "//sphere_packing/cli",
        "//sphere_packing/core",
        "//sphere_packing/lattices",
        "//sphere_packing/linalg",
        "//sphere_packing/search",
    ],
)

package_group(
    name = "lattices_and_up",
    packages = [
        "//sphere_packing/cli",
        "//sphere_packing/core",
        "//sphere_packing/lattices",
        "//sphere_packing/search",
    ],
)

package_group(
    name = "core_and_search_and_up",
    packages = [
        "//sphere_packing/cli",
        "//sphere_packing/core",
        "//sphere_packing/search",
    ],
)

package_group(
    name = "search_and_cli",
    packages = [
        "//sphere_packing/cli",
        "//sphere_packing/search",
    ],
)

package_group(
    name = "cli_only",
    packages = ["//sphere_packing/cli"],
)

# ---------------------------------------------------------------------------
# Layering guard.
#
# Visibility stops a bad dependency being *written*; this proves none exists.
# genquery runs at analysis time and is hermetic, so `bazel test
# //sphere_packing/...` now checks the architecture rather than trusting it.
#
# This is the check that would have caught both faults this restructure found by
# hand: search/shell_pool -> core:certificate (one hash function, which dragged
# protobuf into all seven binaries), and the phantom
# search:section_search_test -> core:constructions dep never included.
#
# LIBRARY targets only, listed explicitly. The three search TESTS that pull
# catalogue fixtures out of core are legitimate and deliberately not covered.
# Adding a cc_library means adding it to the list below -- which is the point:
# a new library joins the layering contract by an explicit, reviewable edit.
#
# The scope is the ten binaries; their transitive closure contains every
# first-party library, and genquery requires queried targets to lie inside it.

_BINARIES = [
    "//sphere_packing/cli:build_pool_cache_main",
    "//sphere_packing/cli:cs82_cor8_main",
    "//sphere_packing/cli:describe_cert_main",
    "//sphere_packing/cli:chain_main",
    "//sphere_packing/cli:section_extension_main",
    "//sphere_packing/cli:kissing_scan_main",
    "//sphere_packing/cli:section_search_main",
    "//sphere_packing/cli:section_covering_main",
    "//sphere_packing/cli:section_dual_main",
    "//sphere_packing/cli:verify_main",
]

genquery(
    name = "linalg_library_deps",
    expression = "deps(//sphere_packing/linalg:linalg + //sphere_packing/linalg:lattice_ops + //sphere_packing/linalg:saturation)",
    scope = _BINARIES,
)

genquery(
    name = "lattices_library_deps",
    expression = "deps(//sphere_packing/lattices:golay + //sphere_packing/lattices:ternary_codes + //sphere_packing/lattices:leech + //sphere_packing/lattices:p48pq + //sphere_packing/lattices:p48nm + //sphere_packing/lattices:ambients)",
    scope = _BINARIES,
)

genquery(
    name = "core_library_deps",
    expression = "deps(//sphere_packing/core:packing + //sphere_packing/core:realize_section + //sphere_packing/core:section_spec + //sphere_packing/core:leech_packings + //sphere_packing/core:cs96_sections + //sphere_packing/core:chlww25_sections + //sphere_packing/core:cs82_cor8 + //sphere_packing/core:chain_sections + //sphere_packing/core:certificate)",
    scope = _BINARIES,
)

genquery(
    name = "search_library_deps",
    expression = "deps(//sphere_packing/search:bounded_memo + //sphere_packing/search:cluster_engine + //sphere_packing/search:simplex_score + //sphere_packing/search:shell_pool + //sphere_packing/search:contacts + //sphere_packing/search:section_search)",
    scope = _BINARIES,
)

sh_test(
    name = "layering_test",
    srcs = ["layering_test.sh"],
    data = [
        ":core_library_deps",
        ":lattices_library_deps",
        ":linalg_library_deps",
        ":search_library_deps",
    ],
)
