#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE PYTHONPATH
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
work=$(mktemp -d "${TMPDIR:-/tmp}/rank13.XXXXXXXX")
trap 'rm -rf "$work"' EXIT
sp=${SAGE_PYTHON:-python3}
lean=${LEAN:-lean}
check() {
    label=$1
    shift
    "$@" > "$work/$label.log"
    cmp "$work/$label.log" "results/$label.log"
    printf 'OK  %s\n' "$label"
}
arithmetic() {
    check lower "$sp" lower.py
    check certificate "$sp" certificate.py
    SAGE_PYTHON="$sp" sh ../quartic13/verify.sh experiment
    check second "$sp" second.py
    check linear "$sp" linear.py
}
proof() {
    "$lean" --version | grep 'version 4.36.0'
    check lean "$lean" -j1 Minor.lean
}
case "${1:-all}" in
    bound) arithmetic ;;
    binary) check binary_forms "$sp" binary_forms.py ;;
    lean) proof ;;
    all) arithmetic; check binary_forms "$sp" binary_forms.py; proof ;;
    *) echo "Use bound, binary, lean, or all." >&2; exit 2 ;;
esac
