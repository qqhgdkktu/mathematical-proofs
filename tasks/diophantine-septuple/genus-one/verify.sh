#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
tmp=$(mktemp -d "${TMPDIR:-/tmp}/genus-one.XXXXXXXX")
trap 'rm -rf "$tmp"' EXIT
lean="${LEAN:-lean}"
"$lean" --version | grep 'version 4.36.0'
"$lean" -j1 Contact.lean > "$tmp/axioms.log"
cmp axioms.log "$tmp/axioms.log"
cat "$tmp/axioms.log"
python3 -B check.py > "$tmp/symbolic.log"
cmp symbolic.log "$tmp/symbolic.log"
cat "$tmp/symbolic.log"
