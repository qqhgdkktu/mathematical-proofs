"""Profile analysis for all ways to remove a single entry from a sextuple."""
import csv
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import gcd,isqrt
from pathlib import Path
import sys
from controls import remove_one
from census import normalize

def count(b,z):
    n,Q=abs(z.numerator),isqrt(z.denominator)
    assert Q*Q==z.denominator
    lam=1 if n%2 else 2
    assert n%2 or n%8==0
    N=n//(lam*lam)
    X=[]
    for a in (0,)+b:
        v=Q*Q+z.numerator*a
        y=isqrt(v)
        assert v==y*y
        X.append(y)
    P=set()
    for x,y in combinations(X,2):
        u=gcd(N,(x-y)//lam)
        v=gcd(N,(x+y)//lam)
        assert u*v==N and gcd(u,v)==1
        P.add(min(u,v))
    return len(P)
def run(path):
    results=[]
    with open(path) as f:
        for r in csv.DictReader(f):
            t=tuple(map(Fraction,r['entries'].split()))
            normalize(t)
            c=[count(b,z) for n,i,b,z in remove_one(t)]
            results.append((r['id'],c))
    print('Pair classes per deletion',sorted(Counter(x for _,c in results for x in c).items()))
    print('Deletions without a collision per row',sorted(Counter(c.count(15) for _,c in results).items()))
    print('Minimum per row',sorted(Counter(min(c) for _,c in results).items()))
    print('Collision-free removals (one-based)')
    for i,c in results:
        if 15 in c:
            print(i, [j+1 for j,t in enumerate(c) if t==15])
    print('First rows of each type',[(k,next((i for i,c in results if c.count(15)==k),None)) for k in range(7)])
if __name__=='__main__':
    run(sys.argv[1] if len(sys.argv)>1 else Path(__file__).with_name('data')/'sextuples.csv')
