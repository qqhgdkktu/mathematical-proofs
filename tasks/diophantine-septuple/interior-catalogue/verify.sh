#!/bin/sh
set -eu
[ "$#" -eq 1 ] || { echo "Usage: sh verify.sh /path/to/data/sextuples.csv" >&2; exit 2; }
src=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -f "$tmp/check.log" "$tmp/independent.log"; rmdir "$tmp"' EXIT
python3 -B check.py "$src" > "$tmp/check.log"
diff -u check.log "$tmp/check.log"
if [ -n "${SAGE_PYTHON:-}" ]; then
    # Sage also launches companion executables such as GAP.
    PATH="$(dirname "$SAGE_PYTHON"):$PATH" "$SAGE_PYTHON" -B independent.py "$src" > "$tmp/independent.log"
    diff -u independent.log "$tmp/independent.log"
    echo "SageMath group check passed."
fi
echo "Python check passed."
