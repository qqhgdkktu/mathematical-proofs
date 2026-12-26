"""Check one rational sextuple for every extension recovered by Lemma 3."""
import argparse
import csv
from fractions import Fraction
from math import isqrt
from pathlib import Path
import census as c

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    source=parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--id",help="row of the 443-row sample, e.g. S1177")
    source.add_argument("--entries",help="six space-separated rational numbers in a single quoted argument")
    args=parser.parse_args()
    if args.id:
        with Path(__file__).with_name("sample.csv").open() as f:
            entries=next((x['entries'] for x in csv.DictReader(f) if x['id']==args.id),None)
        if entries is None:
            parser.error("ID not found in sample.csv")
    else:
        entries=args.entries
    try:
        t=tuple(map(Fraction,entries.split()))
        q,g,b=c.normalize(t)
    except (ValueError,ZeroDivisionError,AssertionError):
        parser.error("Expected six distinct nonzero rationals satisfying all fifteen square tests.")
    delta=max(0,*b)-min(0,*b)
    c.LIMIT=isqrt(delta)+1
    print(f"q={q}, g={g}, spread={delta}, trial-division sieve through {c.LIMIT}",flush=True)
    c.PRIMES=c.sieve(c.LIMIT)
    work,passed,hits=c.solve(b)
    print(f"{work} pairs of forms, {passed} after local checks")
    ordinary={x*q/g for x in hits}
    print("Repeated entries",*[str(x) for x in sorted(ordinary.intersection(t))])
    for x in sorted(ordinary.difference(t)):
        print("Distinct extension",x)
    if not ordinary.difference(t):
        print("No distinct extension with a repeated projective product of sign rows.")
        print("A nonzero extension requires at least six prime divisors of the normalized numerator.")
        if g in (1,2):
            print("The same conclusion holds for the ordinary reduced numerator.")
        print("Larger supports are not excluded by this test.")

if __name__=='__main__':
    main()
