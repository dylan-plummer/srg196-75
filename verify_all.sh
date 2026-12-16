#!/usr/bin/env bash
# Regenerate and check everything for note/srg196_75.tex. Python 3.10+; construct.py/family.py: standard library;
# audit scripts: NetworkX, NumPy; symmetry and independent audit: pynauty, python-igraph, SymPy.
set -euo pipefail
PY=${PY:-python3}
ROOT=$(cd "$(dirname "$0")" && pwd)
TMP=$(mktemp -d); trap 'rm -rf "$TMP"' EXIT
export PYTHONDONTWRITEBYTECODE=1 MPLCONFIGDIR="$TMP"
cp -r "$ROOT/construct" "$ROOT/graphs" "$ROOT/verify" "$TMP/"
cd "$TMP"
$PY construct/construct.py > /dev/null; $PY construct/family.py > /dev/null
for f in srg196_75.g6 srg196_120.g6 six_75.g6 six_120.g6 adjacency.txt; do cmp "graphs/$f" "$ROOT/graphs/$f"; done
echo "construct.py and family.py regenerate the graph files byte for byte"
$PY construct/audit.py | cmp - "$ROOT/construct/audit.txt" && echo "audit.py reproduces audit.txt"
$PY construct/symmetry.py | cmp - "$ROOT/construct/symmetry.txt" && echo "symmetry.py reproduces symmetry.txt"
$PY verify/audit_indep.py | cmp - "$ROOT/verify/audit_indep.txt" && echo "audit_indep.py reproduces audit_indep.txt"
$PY verify/audit_fourier.py | cmp - "$ROOT/verify/audit_fourier.txt" && echo "audit_fourier.py reproduces audit_fourier.txt"
if [ "${1:-}" = "--complete" ]; then
  ${CC:-cc} -O2 -o "$TMP/enum" verify/complete/enum.c
  "$TMP/enum" "$TMP/kept.bin"
  $PY verify/complete/search.py "$TMP/kept.bin" | cmp - "$ROOT/verify/complete/search.txt" && echo "search.py reproduces search.txt"
fi
echo "ALL CHECKS PASS"
