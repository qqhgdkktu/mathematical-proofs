#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
py=${PYTHON:-python3}
pari=${PARI_PYTHON:-python3}
out=$(mktemp -d "${TMPDIR:-/tmp}/n5-check.XXXXXXXX")
trap 'rm -rf -- "$out"' EXIT
build() {
  name=$1
  shift
  if [ -n "${GMP_PREFIX:-}" ]; then
    set -- -isystem "$GMP_PREFIX/include" -L"$GMP_PREFIX/lib" "-Wl,-rpath,$GMP_PREFIX/lib" "$@"
  fi
  "${CXX:-c++}" -std=c++20 -O3 "$name.cpp" "$@" -lgmpxx -lgmp -o "$out/$name"
}
case "${1:-quick}" in
  cover)
    "$py" cover.py
    "$py" negative.py
    "$py" rigidity.py
    "$py" moving.py
    "$py" derive.py > "$out/cover.csv"
    cmp cover.csv "$out/cover.csv"
    echo "All parity certificates regenerated." ;;
  graphs)
    "$py" graphs.py
    cat four.in k11.in > "$out/jobs"
    for x in fast verify; do
      build "$x"
      "$out/$x" <"$out/jobs" > "$out/$x.txt"
    done
    "$py" graphs.py "$out/fast.txt" "$out/verify.txt" ;;
  height)
    "${CXX:-c++}" -O3 -std=c++20 budget.cpp -o "$out/budget"
    "$out/budget"
    "$py" screens.py > "$out/one"
    "$py" second.py > "$out/two"
    "${CXX:-c++}" -O3 -std=c++20 height.cpp -o "$out/a"
    "${CXX:-c++}" -O3 -std=c++20 -DSECOND height.cpp -o "$out/b"
    "$out/a" 20 < "$out/one"
    "$out/b" 20 < "$out/two" ;;
  lean)
    "${LEAN:-lean}" Midpoints.lean > "$out/lean.log"
    cmp lean.log "$out/lean.log"
    cat lean.log ;;
  ranks)
    "$pari" quotients.py --pari > "$out/ranks.csv"
    cmp ranks.csv "$out/ranks.csv"
    "$pari" pair_tests.py --pari > "$out/dual.csv"
    cmp dual.csv "$out/dual.csv"
    echo "Quotient and isogenous curve checks passed." ;;
  quick)
    "$py" controls.py
    "$py" quotients.py
    "$py" pair_tests.py
    "$py" graphs.py
    "$py" second.py >/dev/null ;;
  all)
    for check in cover quick lean ranks height graphs; do
      sh run.sh "$check"
    done ;;
  *) echo "Use sh run.sh [quick|cover|graphs|height|lean|ranks|all]" >&2; exit 1 ;;
esac
