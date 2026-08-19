#!/bin/bash
# Asserts that no cc_library in a layer depends on a higher layer.
#
# The layers are base < linalg < lattices < {core, search} < cli, with core and
# search PARALLEL branches: neither may depend on the other's libraries.
set -uo pipefail
d="sphere_packing"
fail=0

check() {  # check <deps-file> <layer> <forbidden-regex>
  local file="$d/$1" layer="$2" forbidden="$3"
  if [[ ! -f "$file" ]]; then echo "MISSING: $file"; fail=1; return; fi
  local bad
  bad=$(grep -E "$forbidden" "$file" || true)
  if [[ -n "$bad" ]]; then
    echo "LAYERING VIOLATION: a cc_library in $layer depends on a higher layer:"
    echo "$bad" | sed 's/^/    /'
    fail=1
  else
    echo "ok: $layer libraries stay at or below their layer"
  fi
}

check linalg_library_deps   "linalg/"   '^//sphere_packing/(lattices|core|search|cli)[:/]'
check lattices_library_deps "lattices/" '^//sphere_packing/(core|search|cli)[:/]'
check core_library_deps     "core/"     '^//sphere_packing/(search|cli)[:/]'
check search_library_deps   "search/"   '^//sphere_packing/(core|cli)[:/]'

exit $fail
