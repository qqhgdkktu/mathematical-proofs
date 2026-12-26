#!/bin/sh
set -eu
cd "$(dirname "$0")"
export S="$PWD/code/base"
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
P=${PYTHON:-python3}
tmp=$(mktemp -d)
trap 'rm -f "$tmp/orders.log" "$tmp/audit.log" "$tmp/gap.log" "$tmp/fourier.log"; rmdir "$tmp"' EXIT
run_check() {
  file=$1
  shift
  "$P" -B "$@" > "$tmp/$file.log"
  diff -u "checks/$file.log" "$tmp/$file.log"
  printf '%s passed\n' "$file"
}
run_check orders code/others/verify.py "$S"
run_check audit code/others/audit.py "$S"
run_check gap code/gap.py
run_check fourier supplements/fourier.py
grep 'lower bound' "$tmp/gap.log"
