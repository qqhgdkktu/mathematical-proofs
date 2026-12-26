"""Upgrade 47 earlier rank-one exclusions to point lists on C_B.
Run: python3 expand.py sextuples.csv /path/to/unbounded/results.csv
Requires five.py, complete.csv and primes47.json in this directory.
"""
import csv
import hashlib
import json
import sys
from pathlib import Path
from fractions import Fraction as F
import five

HERE = Path(__file__).resolve().parent
RANK_HASH = '78418be3c0427ec47701af5ea4b02697ee1718435adc6ed331c20e9974e05299'

def rank_rows(rows, path):
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==RANK_HASH
    with open(path) as f:
        rank = {r['id']: r for r in csv.DictReader(f) if r['factors']=='6' and r['rank_upper']=='1'}
    assert len(rank)==65
    for k,r in rank.items():
        assert r['rank_lower']=='1' and r['theorem']=='2'
        assert tuple(F(r['a%d'%i]) for i in range(1,7))==rows[k]
    with (HERE/'complete.csv').open() as f:
        known = {r['id'] for r in csv.DictReader(f)}
    assert len(known)==69 and len(known & rank.keys())==18
    cases = json.loads((HERE/'primes47.json').read_text())
    assert len(cases)==47 and cases.keys()==rank.keys()-known
    assert (known|rank.keys()).isdisjoint({'S3389','S4106'}|five.CASES.keys())
    return cases

if __name__=='__main__':
    rows=five.inputs(sys.argv[1])
    extra=rank_rows(rows,sys.argv[2])
    five.CASES.update(extra)
    for k in sorted(extra):
        five.verify(k,rows[k])
    print('47 distinct further eight-point lists using the rank bounds for Table 1.')
