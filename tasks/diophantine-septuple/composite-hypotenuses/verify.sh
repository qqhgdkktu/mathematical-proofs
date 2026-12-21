#!/bin/sh
# Run sh verify.sh with Python >= 3.10 (assertions enabled) and PARI/GP 2.17.4.
# The three input tables from rStation 246 are reused as published.
# To compile the paper separately run tectonic composite.tex.
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
shasum -a 256 -c SHA256SUMS
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cp *.py prime-excluded.csv joint.csv joint-line.csv "$work/"
(
 cd "$work"
 python3 composite.py 100000 triples.csv >counts.log
 python3 confirm.py >gp.log
 python3 signed.py >signed.log
 python3 audit.py >audit.log
)
for f in triples.csv additional.csv signed.csv joint-composite.csv counts.log gp.log signed.log audit.log; do
 cmp "$work/$f" "$f"
done
cat gp.log audit.log
