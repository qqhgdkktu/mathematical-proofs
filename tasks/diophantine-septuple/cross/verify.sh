#!/bin/sh
# From an extracted archive, run sh verify.sh /path/to/sextuples.csv.
# --general repeats the two general bounds without Lean or third-party packages.
set -eu
[ "$#" -eq 1 ] || { echo "usage: sh verify.sh --general | /path/to/sextuples.csv" >&2; exit 2; }
src=$1
case "$src" in --general|/*) ;; *) src="$PWD/$src" ;; esac
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT HUP INT TERM
py=${SAGE_PYTHON:-python3}
"$py" -B -c 'import sys; sys.exit(0 if sys.version_info >= (3,10) and __debug__ else 1)'
if [ "$src" != --general ]; then
    "$py" -B -c 'import hashlib,sys,pathlib
if hashlib.sha256(pathlib.Path(sys.argv[1]).read_bytes()).hexdigest() != "d10995b7a9c7158d4530970ab25bce1da10957dc8c75fff2da132891b2ac6496":
    sys.exit("Wrong input digest. Use data/sextuples.csv from paper 109 v2.")' "$src"
fi
for p in counts second threshold; do
    "$py" -B "$p.py" > "$tmp/$p.log"
    diff -u "$p.log" "$tmp/$p.log"
    echo "OK  $p.py"
done
if [ "$src" = --general ]; then
    "$py" -B -c 'from choices import verify_zero,verify_blocks,control; verify_zero(); verify_blocks(); control()'
    exit 0
fi
for p in ledger dup check; do
    if [ "$p" = check ]; then
        "$py" -B check.py "$src" "$tmp/rows.csv" > "$tmp/check.log"
        cmp rows.csv "$tmp/rows.csv"
    else
        "$py" -B "$p.py" "$src" > "$tmp/$p.log"
    fi
    diff -u "$p.log" "$tmp/$p.log"
    echo "OK  $p.py"
done
"$py" -B choices.py "$tmp" > "$tmp/choices.log"
diff -u choices.log "$tmp/choices.log"
cat "$tmp/choices.log"
lean --version | grep -F 'version 4.36.0'
lean Cross.lean > "$tmp/cross-lean.log"
diff -u cross-lean.log "$tmp/cross-lean.log"
if grep -E 'sorryAx|warning:|error:' "$tmp/cross-lean.log"; then exit 1; fi
test "$(grep -Fc 'depends on axioms: [propext, Classical.choice, Quot.sound]' "$tmp/cross-lean.log")" -eq 6
echo 'OK  Cross.lean and six axiom reports'
