#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -f "$tmp/run.log"; rmdir "$tmp"' EXIT
mode=${1:-full}
case "$mode" in
    full) jobs="growth joint alternate rank tangent frontier tables";;
    core) jobs="rank tangent frontier tables";;
    *) echo "Use full or core" >&2; exit 2;;
esac
for n in $jobs
do
    "${PYTHON_BIN:-python3}" -B "$n.py" > "$tmp/run.log"
    cmp "$n.log" "$tmp/run.log"
    echo "$n PASS"
done
if [ "$mode" = full ]; then cmp joint.log alternate.log; fi
