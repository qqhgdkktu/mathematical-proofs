#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONPATH="$(cd ../prior/checks && pwd)"
export PYTHONDONTWRITEBYTECODE=1
tmp=$(mktemp -d)
trap 'rm -f "$tmp/run.log"; rmdir "$tmp"' EXIT
mode=${1:-full}
case "$mode" in
    full) jobs="interval extend alternative";;
    core) jobs="";;
    *) echo "Use full or core" >&2; exit 2;;
esac
for n in $jobs classproof rank13 tangent13 remaining heights collisions
do
    "${PYTHON_BIN:-python3}" -B "$n.py" > "$tmp/run.log"
    cmp "$n.log" "$tmp/run.log"
    echo "$n PASS"
done
cmp extend.log alternative.log
