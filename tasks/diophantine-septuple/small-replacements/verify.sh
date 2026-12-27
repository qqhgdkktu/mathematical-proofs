#!/bin/sh
set -eu
cd "$(dirname "$0")"
case "${1-}" in
  ""|--full|--quick) ;;
  *) echo "Use sh verify.sh [--quick|--full]" >&2; exit 2 ;;
esac
export PYTHONDONTWRITEBYTECODE=1
p=${PYTHON:-python3}
compiler=${CXX:-c++}
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
if [ -e SHA256SUMS ]; then shasum -a 256 -c SHA256SUMS; fi
cp *.py bases.txt "$tmp"
"$compiler" -std=c++17 -Wall -Wextra -pedantic -O3 small.cpp -o "$tmp/box"
(cd "$tmp" && "$p" orbit.py "$tmp/box" > census.log)
for f in census.log witnesses.csv bounds.csv; do cmp "$tmp/$f" "$f"; done
"$p" audit.py
"$p" tables.py
if [ "${1-}" = --quick ]; then exit 0; fi
"$compiler" -std=c++17 -Wall -Wextra -pedantic -O3 pairs.cpp -o "$tmp/pairs"
"$tmp/pairs" 2000 > "$tmp/filter" 2> "$tmp/count"
cat "$tmp/count"
grep -Fxq 'bound 2000 pairs 74119371 survivors 823 positive 46328560 ties 638' "$tmp/count"
"$p" enumerate_bases.py 2000 < "$tmp/filter" > "$tmp/generated"
cmp bases.txt "$tmp/generated"
echo 'Verified 355 bases from all pairs.'
if [ "${1-}" = --full ]; then
    "$tmp/pairs" 1999 > "$tmp/boundary" 2> "$tmp/n"
    grep -Eq '^bound 1999 pairs 73875010 survivors [0-9]+ positive 46188859 ties 638$' "$tmp/n"
    cat "$tmp/n"
    "$tmp/pairs" 2000 --uncancelled > "$tmp/uncancelled"
    "${SAGE_PYTHON:-python3}" pari_audit.py < "$tmp/uncancelled"
    "${LEAN:-lean}" --version | grep -F 'version 4.36.0'
    "${LEAN:-lean}" Orbit.lean > "$tmp/lean.log"
    cmp lean.log "$tmp/lean.log"
    cat "$tmp/lean.log"
fi
