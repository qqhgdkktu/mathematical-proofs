#!/bin/sh
set -eu
cd "$(dirname "$0")"
base=$(pwd)
tmp=$(mktemp -d)
trap 'rm -f "$tmp/data9.json" "$tmp/data-9.json" "$tmp/projection" "$tmp/primes" "$tmp/expected"; rmdir "$tmp"' EXIT
cd "$tmp"
export PYTHONPATH="$base/.."
python3 -B "$base/independent.py" > projection
cmp projection "$base/independent.log"
grep -v '^Forced primes' "$base/../joint.log" >expected
cmp projection expected
python3 -B "$base/primecheck.py" >primes
cmp primes "$base/primecheck.log"
python3 -B "$base/pell.py" >projection
cmp projection "$base/pell.log"
echo "Quotient spaces, denominator divisors and six norm obstructions PASS"
