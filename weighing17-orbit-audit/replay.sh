#!/bin/sh
set -eu
ROOT=$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)
if [ "$#" -ne 6 ]; then
    echo 'usage: replay.sh CATALOGUE ROOTLESS_BRANCHES CENSUS POSITIVE_INPUTS EXPORTED_FAMILIES SCRATCH' >&2
    exit 2
fi
CATALOGUE=$1
BRANCHES=$2
CENSUS=$3
POSITIVE=$4
EXPORTS=$5
OUT=$6
PY=${PYTHON:-python3}
COMPILER=${CXX:-c++}
WORKERS=${WORKERS:-3}
mkdir -p "$OUT"
"$PY" "$ROOT/audit_coverage.py" "$CATALOGUE" "$BRANCHES" - "$OUT/coverage-41.txt" --export-native "$OUT/rooted-input.txt"
"$COMPILER" -std=c++20 -O3 -Wall -Wextra -Werror "$ROOT/rooted_completion.cpp" -o "$OUT/rooted_completion"
"$OUT/rooted_completion" "$OUT/rooted-families.txt" --pairs < "$OUT/rooted-input.txt" > "$OUT/rooted-native.log"
"$PY" "$ROOT/verify_rooted_log.py" "$OUT/coverage-41.txt" "$OUT/rooted-native.log" "$OUT/rooted-families.txt" --require-pairs
"$COMPILER" -std=c++20 -O3 -Wall -Wextra -Werror "$ROOT/rootless_full.cpp" -o "$OUT/rootless_full"
"$PY" "$ROOT/run_rootless.py" "$OUT/rootless_full" "$BRANCHES" "$OUT" --workers "$WORKERS"
"$PY" "$ROOT/verify_rootless_exports.py" "$CATALOGUE" "$BRANCHES" "$CENSUS" "$POSITIVE" "$EXPORTS" --native-census "$OUT/rootless-native.log" --native-families "$OUT/rootless-native-families.txt"
