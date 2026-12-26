#!/bin/sh
# Run from the extracted directory. No dependency download or file overwrites.
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT HUP INT TERM
python3 -c 'import sys; assert sys.version_info >= (3,10) and __debug__'
for program in counts second checks forms; do
    python3 -B "$program.py" > "$tmp/$program.log"
    diff -u "$program.log" "$tmp/$program.log"
    printf 'OK  %s\n' "$program.py"
done
if [ "${1:-}" = "--python-only" ]; then exit 0; fi
lean --version | grep -F 'version 4.36.0'
for pair in Joint:lean Recovery:recovery; do
    source=${pair%:*}.lean
    log=${pair#*:}.log
    lean "$source" > "$tmp/$log"
    diff -u "$log" "$tmp/$log"
    if grep -E 'sorryAx|warning:|error:' "$tmp/$log"; then exit 1; fi
    printf 'OK  %s\n' "$source"
done
