#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE PYTHONPATH
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
work=$(mktemp -d "${TMPDIR:-/tmp}/orbit-rank.XXXXXXXX")
trap 'rm -rf "$work"' EXIT
py=${PYTHON:-python3}
sp=${SAGE_PYTHON:-python3}
lean=${LEAN:-lean}
check() {
    label=$1
    shift
    "$@" > "$work/$label.log" || { cat "$work/$label.log"; exit 1; }
    diff -u "results/$label.log" "$work/$label.log"
    printf 'OK  %s\n' "$label"
}
quick() {
    check anchor "$py" ../quartic13/anchor.py
    for name in sieve primary repro lean_inputs residues parity_check classification uniform_disks
    do
        check "$name" "$py" "$name.py"
    done
    check choose "$py" choose.py --check
    "$py" choose.py 13 | grep -q 'B_{01,2} and B_{23,2}'
    "$py" choose.py -5 | grep -q 'B_{02,2} and B_{13,2}'
    if "$py" choose.py 2 > "$work/invalid" 2>&1; then exit 1; fi
    grep -q "odd index" "$work/invalid"
    printf 'OK  index command\n'
}
sage() {
    for name in sieve_sage primary_sage auxiliary complementary generic supports halving halving_exact heights tamagawa
    do
        check "$name" "$sp" "$name.py"
    done
}
formal() {
    "$lean" --version | grep 'version 4.36.0'
    check lean "$lean" -j1 Coverage.lean
    check minors "$lean" -j1 Minors.lean
    check lattice "$lean" -j1 Lattice.lean
}
case "${1:-all}" in
    quick) quick ;;
    sage) sage ;;
    lean) formal ;;
    all) quick; sage; formal ;;
    *) echo "Use quick, sage, lean, or all." >&2; exit 2 ;;
esac
