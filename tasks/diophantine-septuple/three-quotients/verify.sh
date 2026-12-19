#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
unset PYTHONOPTIMIZE PYTHONPATH
py=${PYTHON:-python3}
sp=${SAGE_PYTHON:-python3}
lean=${LEAN:-lean}
tmp=$(mktemp -d "${TMPDIR:-/tmp}/three-quotients.XXXXXXXX")
trap 'rm -rf "$tmp"' EXIT
check_output() {
    name="$1"
    shift
    echo "Checking $name"
    "$@" > "$tmp/$name.log"
    cmp "results/$name.log" "$tmp/$name.log"
}
quick_checks() {
    check_output anchors "$py" -B ../quadratic3457/anchors.py
    for script in arithmetic descent cantor local83 residues83 fixed joint ct_products compare_tables; do
        check_output "$script" "$py" -B "$script.py"
    done
}
sage_checks() {
    for script in descent_sage independent13 sage_fixed; do
        check_output "$script" "$sp" -B "$script.py"
    done
}
lean_checks() {
    "$lean" --version | grep 'version 4.36.0'
    check_output lean "$lean" -j1 Criterion.lean
}
case "${1:-quick}" in
    quick) quick_checks ;;
    sage) sage_checks ;;
    lean) lean_checks ;;
    flynn)
        check_output local83 "$py" -B local83.py "${2:?supply Flynn formula directory}"
        check_output fixed "$py" -B fixed.py "$2" ;;
    pairing) check_output replay "$py" -B replay.py ;;
    all) quick_checks; lean_checks; sage_checks ;;
    *) echo 'Usage: sh verify.sh [quick|sage|lean|pairing|flynn DIR|all]' >&2; exit 2 ;;
esac
echo 'All selected checks matched the recorded output.'
