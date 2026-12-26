#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python3 shared_five.py > "$tmp/shared-five.csv"
cmp "$tmp/shared-five.csv" shared-five.csv
echo 'Python reproduced all 44 shared five-element sets and both candidates in every row.'
if [ -n "${GMP_PREFIX:-}" ]; then
  "${CXX:-c++}" -std=c++17 -O3 -isystem "$GMP_PREFIX/include" -L"$GMP_PREFIX/lib" \
      -Wl,-rpath,"$GMP_PREFIX/lib" overlap_check.cpp -lgmpxx -lgmp -o "$tmp/gmp-overlap"
  "$tmp/gmp-overlap" < data/sextuples.csv > "$tmp/check.log"
  cmp "$tmp/check.log" shared-gmp.log
  cat "$tmp/check.log"
  echo 'GMP cross-check of all common five-element sets reproduced.'
fi
