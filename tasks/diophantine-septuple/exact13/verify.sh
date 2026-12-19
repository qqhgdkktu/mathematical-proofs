#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE PYTHONPATH
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
work=$(mktemp -d "${TMPDIR:-/tmp}/exact13.XXXXXXXX")
trap 'rm -rf "$work"' EXIT
sp=${SAGE_PYTHON:-python3}
lean=${LEAN:-lean}

check() {
    label=$1
    shift
    "$@" > "$work/$label.log" || { cat "$work/$label.log"; exit 1; }
    diff -u "results/$label.log" "$work/$label.log"
    printf 'OK  %s\n' "$label"
}
criterion() {
    check check_fixed "$sp" check_fixed.py
}
descent() {
    for name in lower selmer012 second linear projections binary_forms
    do
        check "$name" "$sp" "$name.py"
    done
}
audit() {
    check crosscheck "$sp" crosscheck.py
    check polar "$sp" polar.py
}
formal() {
    "$lean" --version | grep 'version 4.36.0'
    check lean "$lean" -j1 Ranks.lean
}
case "${1:-all}" in
    criterion) criterion ;;
    descent) descent ;;
    audit) audit ;;
    lean) formal ;;
    all) criterion; descent; audit; formal ;;
    *) echo "Use criterion, descent, audit, lean, or all." >&2; exit 2 ;;
esac
