#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -f "$tmp/run.log"; rmdir "$tmp"' EXIT
for n in twist growth check_plus check_minus field joint alternate
do
    "${PYTHON_BIN:-python3}" -B "$n.py" > "$tmp/run.log"
    cmp "$n.log" "$tmp/run.log"
    echo "$n PASS"
done
cmp joint.log alternate.log
