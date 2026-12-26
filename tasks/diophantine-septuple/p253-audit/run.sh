#!/bin/sh
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
python3 -c 'import sys; assert sys.version_info >= (3,11) and __debug__'
python3 ct-audit/audit.py sup
python3 ct-audit/audit.py sup --extra .
python3 ct-audit/controls.py sup .
python3 check0192.py
for dataset in original additional alternative; do
    python3 fullcurve/verify.py "fullcurve/$dataset.json"
done
python3 second_rank.py
python3 survey.py >/dev/null
python3 from_flynn.py flynn
python3 anchors.py
python3 disk3892.py
python3 height3892.py
python3 fullcurve/height_check.py special.json
python3 -u paired_proof.py
python3 pair-review/projection.py
python3 pair-review/slopes.py .
echo 'All primary checks passed.'
