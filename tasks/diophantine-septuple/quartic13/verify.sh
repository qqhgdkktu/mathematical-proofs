#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE PYTHONPATH
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
tmp=$(mktemp -d "${TMPDIR:-/tmp}/quartic13.XXXXXXXX")
trap 'rm -rf "$tmp"' EXIT
py=${PYTHON:-python3}
sp=${SAGE_PYTHON:-python3}
lean=${LEAN:-lean}
check() {
    label=$1
    shift
    "$@" > "$tmp/$label.log"
    cmp "$tmp/$label.log" "results/$label.log"
    printf 'OK  %s\n' "$label"
}
quick() {
    check anchor "$py" anchor.py
    check orbit "$py" orbit.py
    check marks "$py" marks.py
    check p83 "$py" logarithms.py 83
    check p103 "$py" logarithms.py 103
}
proof() {
    "$lean" --version | grep 'version 4.36.0'
    check lean "$lean" -j1 Determinants.lean
}
case "${1:-quick}" in
    quick) quick ;;
    sage) check sage "$sp" independent.py ;;
    lean) proof ;;
    experiment) check tangent "$sp" tangent.py ;;
    all) quick; proof; check sage "$sp" independent.py; check tangent "$sp" tangent.py ;;
    *) echo "Use quick, sage, lean, experiment, or all." >&2; exit 2 ;;
esac
