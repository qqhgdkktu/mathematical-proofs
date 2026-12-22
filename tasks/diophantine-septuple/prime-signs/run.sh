#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python3 selection.py
python3 sign_lemma.py > "$tmp/sign.log"
cmp "$tmp/sign.log" sign.log
python3 deletion.py > "$tmp/deletion.log"
cmp "$tmp/deletion.log" deletion.log
python3 parity.py > "$tmp/parity.log"
cmp "$tmp/parity.log" parity.log
python3 census.py > "$tmp/verified.csv"
cmp "$tmp/verified.csv" verified.csv
python3 controls.py > "$tmp/controls.log"
cmp "$tmp/controls.log" controls.log
cat "$tmp/controls.log"
if [ -n "${LEAN:-}" ]; then
  "$LEAN" --version
  "$LEAN" Signs.lean > "$tmp/lean.log"
  cmp "$tmp/lean.log" lean.log
  cat "$tmp/lean.log"
fi
if [ -n "${GMP_PREFIX:-}" ]; then
  "${CXX:-c++}" -std=c++17 -O3 -isystem "$GMP_PREFIX/include" -L"$GMP_PREFIX/lib" \
      -Wl,-rpath,"$GMP_PREFIX/lib" crosscheck.cpp -lgmpxx -lgmp -o "$tmp/gmp-check"
  "$tmp/gmp-check" < sample.csv > "$tmp/check.csv"
  cmp "$tmp/check.csv" crosscheck-rational.csv
  echo 'GMP cross-check reproduced.'
fi
