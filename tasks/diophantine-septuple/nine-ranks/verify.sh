#!/bin/sh
# Use a SageMath Python for number fields and a Lean 4.36.0 executable.
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
unset PYTHONOPTIMIZE
PYTHON=${PYTHON:-python3}
SAGE_PYTHON=${SAGE_PYTHON:-python3}
LEAN=${LEAN:-lean}
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
mode=${1:-quick}
run() {
    name=$1
    shift
    echo "checking $name"
    "$@" > "$tmp/$name.log"
    diff -u "results/$name.log" "$tmp/$name.log"
}
ordinary() {
    for f in separation checks/division_check parity/nine parity/nine_audit cycles/verify_cycles cycles/verify_jets cycles/census cycles/index; do
        run "${f##*/}" "$PYTHON" -B "$f.py"
    done
}
sage_checks() {
    for f in independent cycles/audit_cycles cycles/audit_kummer cycles/wronskian olive/replacements olive/olive_audit; do
        run "${f##*/}" "$SAGE_PYTHON" -B "$f.py"
    done
}
formal() {
    "$LEAN" --version | grep -F 'version 4.36.0'
    run lean "$LEAN" -j1 Finite.lean
}
descent() { run descent "$SAGE_PYTHON" -B v17/descent.py; }
tate() { run nine_tate "$SAGE_PYTHON" -B parity/nine_tate.py; }
case "$mode" in
    quick) ordinary ;;
    sage) sage_checks ;;
    lean) formal ;;
    v17) descent ;;
    tate) tate ;;
    all) ordinary; formal; sage_checks; descent; tate ;;
    census)
        if [ "$#" != 2 ]; then echo "provide the local path of sextuples.csv (paper 191 v2)" >&2; exit 2; fi
        run census_full "$PYTHON" -B cycles/census.py "$2"
        run census_signs "$SAGE_PYTHON" -B cycles/census_signs.py "$2"
        tail -n 1 "$tmp/census_full.log" > "$tmp/fingerprint"
        tail -n 1 "$tmp/census_signs.log" | diff -u "$tmp/fingerprint" -
        ;;
    *) echo "usage: sh verify.sh quick|sage|lean|v17|tate|all|census" >&2; exit 2 ;;
esac
echo "$mode passed"
