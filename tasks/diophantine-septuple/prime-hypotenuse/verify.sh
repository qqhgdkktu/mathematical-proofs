#!/bin/sh
set -eu
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export PYTHONDONTWRITEBYTECODE=1
case "${1:-quick}" in quick|all|rescan) ;; *) echo "Use quick, all or rescan" >&2; exit 2 ;; esac
python3 pattern.py
python3 appendix/certificate.py
python3 census.py 100000 "$tmp/catalogue.csv"
cmp catalogue.csv "$tmp/catalogue.csv"
python3 tables.py higher.csv "$tmp"
cmp excluded.csv "$tmp/excluded.csv"
cmp joint.csv "$tmp/joint.csv"
python3 appendix/reciprocity.py
python3 appendix/union.py
python3 appendix/sieve_checks.py
if [ "${1:-quick}" != quick ]; then
    : "${SAGE_PYTHON:?Set SAGE_PYTHON to the Python executable in SageMath}"
    "$SAGE_PYTHON" identities.py
    "$SAGE_PYTHON" sage_crosscheck.py
    "$SAGE_PYTHON" pari_check.py catalogue.csv
    gp -fq < check_ranks.gp > "$tmp/ranks.txt"
    cmp small-ranks.txt "$tmp/ranks.txt"
    "$SAGE_PYTHON" higher_check.py higher.csv catalogue.csv
fi
if [ "${1:-quick}" = rescan ]; then
    "$SAGE_PYTHON" higher.py 100000 "$tmp/higher.csv"
    cmp higher.csv "$tmp/higher.csv"
fi
echo "Verification passed (${1:-quick})."
