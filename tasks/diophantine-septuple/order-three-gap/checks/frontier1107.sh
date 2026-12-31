#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONPATH="$(cd ../prior/checks && pwd)"
export PYTHONDONTWRITEBYTECODE=1
tmp=$(mktemp -d)
trap 'rm -f "$tmp/run.log"; rmdir "$tmp"' EXIT
for n in triangle rank1107 extra exact
do
    "${PYTHON_BIN:-python3}" -B "$n.py" > "$tmp/run.log"
    cmp "$n.log" "$tmp/run.log"
    echo "$n PASS"
done
