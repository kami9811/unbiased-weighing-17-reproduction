#!/bin/sh
set -eu
if [ "$#" -lt 1 ] || [ "$#" -gt 3 ]; then
    echo 'Usage: sh replay.sh W-17-9.magma [17.magma|-] [workers]' >&2
    exit 2
fi
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
py=${PYTHON:-python3}
cxx=${CXX:-c++}
workers=${3:-4}
"$py" -B "$here/ternary.py" "$1" "$work/branches"
"$py" -B "$here/audit_extensions.py" "$1" "$work/branches"
"$py" -B "$here/check_witness.py" "$1" "$work/branches"
if [ "${2:--}" != "-" ]; then
    "$py" -B "$here/short_triples.py" "$2" > "$work/triples.txt"
    diff -u "$here/triples.txt" "$work/triples.txt"
    "$py" -B "$here/audit_triples.py" "$2"
fi
"$cxx" -std=c++20 -O3 "$here/frame_search.cpp" -o "$work/frames"
"$cxx" -std=c++20 -O3 "$here/audit_frames.cpp" -o "$work/audit"
"$py" -B "$here/run_branches.py" "$work/frames" "$work/branches" "$work/primary.txt" --workers "$workers"
"$py" -B "$here/run_branches.py" "$work/audit" "$work/branches" "$work/audit.txt" --audit --workers "$workers"
"$py" -B "$here/compare.py" "$work/primary.txt" "$work/audit.txt" "$work/branches" "$work/census.txt"
diff -u "$here/census.txt" "$work/census.txt"
