#!/bin/sh
# Usage: sh verify.sh /absolute/path/sextuples.csv /absolute/path/263.zip /absolute/path/ctpairing/verify.py
set -eu
[ "$#" -eq 3 ] || { echo "supply the catalogue, rank archive and original verifier" >&2; exit 2; }
CSV=$1
ZIP=$2
CHECK=$3
P=$(command -v python3)
SAGE_PYTHON=$(command -v "$SAGE_PYTHON")
LEAN=$(command -v "$LEAN")
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT
cd "$(dirname "$0")"
shasum -a 256 -c SHA256SUMS > "$TMP/hashes"
cp -R code point-lists "$TMP/"
cd "$TMP/code"
compare(){
    label=$1
    shift
    "$@" > "$TMP/out"
    cmp "$label" "$TMP/out"
    echo "OK $label"
}
compare covers.log "$P" -B covers.py
compare spectrum.log "$P" -B spectrum.py
compare branch_check.log "$P" -B branch_check.py
"$P" -B universal21.py
compare lean.log "$LEAN" Maps.lean
compare controls.log "$SAGE_PYTHON" -B controls.py
compare triples.log "$P" -B triples.py "$CSV"
compare boundary.log "$P" -B boundary.py "$CSV"
compare positive.log "$P" -B positive.py
compare minimum.log "$P" -B minimum.py "$CSV"
compare quartets.txt "$SAGE_PYTHON" -B quartets.py "$CSV"
"$P" -B examples.py "$CSV" > "$TMP/expected.csv" 2> "$TMP/witness.log"
cmp examples.csv "$TMP/expected.csv"
compare direct.log "$P" -B direct.py "$CSV"
cp remaining.csv "$TMP/expected-remaining.csv"
compare tally.log "$P" -B tally.py "$CSV"
cmp remaining.csv "$TMP/expected-remaining.csv"
cd "$TMP/point-lists"
compare five.log "$P" -B five.py "$CSV" "$ZIP"
compare expand.log "$P" -B expand.py "$CSV" earlier-ranks.csv
compare check_extra.log "$P" -B check_extra.py "$CSV" "$CHECK"
compare all126.log "$P" -B allrows.py "$CSV" earlier-ranks.csv paired.json ranks/S2717.json ranks/S3820.json ranks/S3206.json
compare allbranches.log "$P" -B allbranches.py "$CSV" rows126.csv
shasum -a 256 -c SHA256SUMS > "$TMP/point-hashes"
echo 'Verified the local tests and output files. See point-lists/SOURCES.md for the separate rank inputs.'
