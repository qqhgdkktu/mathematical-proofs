#!/bin/sh
set -eu
cd "$(dirname "$0")"
export LC_ALL=C
: "${PYTHON:=python3}"
: "${CXX:=c++}"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cp -R anchor graph moving surface literature eth-check *.py "$work/"
runcheck(){
  script=$1
  gold=$2
  shift 2
  "$PYTHON" -B "$script" "$@" > "$work/check.out"
  cmp "$work/check.out" "$gold"
  echo "$script verified"
}
base=$PWD
cd "$work"
runcheck controls70.py "$base/counts.log"
runcheck torsion35.py "$base/torsion35.log"
runcheck lift48.py "$base/lift48.log"
cd surface
runcheck check.py check.log
cd ../literature
runcheck signed_det.py signed_det.log
runcheck cycle.py cycle.log
cd ../anchor
runcheck section20.py section20.log
runcheck finite_places.py finite_places.log
runcheck wider.py wider.log
runcheck control.py control.log
runcheck verify.py verify.log
if test "$#" -gt 0; then
  test "$1" = full
  for prog in seed cross; do
    "$CXX" -std=c++17 -O3 "$prog.cpp" -o "$work/$prog"
  done
  "$work/seed" 100000 > "$work/seed.out"
  cmp "$work/seed.out" rows100000
  "$work/cross" 100000 > "$work/cross.out"
  cut -d' ' -f1-7 rows100000 | sort > "$work/first"
  sort "$work/cross.out" > "$work/second"
  cmp "$work/first" "$work/second"
  echo "both enumerations through 100000 verified"
fi
cd ../moving
runcheck replay.py replay.out
cd ../graph
rm -f extra5.tsv
runcheck controls.py controls.log sextuples.csv.xz
cmp extra5.tsv "$base/graph/extra5.tsv"
runcheck family.py family.log
runcheck grow.py grow.log
cd ../eth-check
runcheck check.py check.log
cmp witness.tsv "$base/eth-check/witness.tsv"
cmp boundary.tsv "$base/eth-check/boundary.tsv"
runcheck witness.py witness.log
echo "all checks passed"
