"""Recompute the signed Taylor congruence on every sixth-element deletion.

For one fixed mask, all local signs of the product are equal if and only
if the product (after padding by Q) is congruent to Q^6 or -Q^6 modulo
lambda*N. This also covers n=1, for which both signs work.
"""
import csv
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import gcd,isqrt,prod
from pathlib import Path
from controls import remove_one

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

def check(b,z):
    Q=isqrt(z.denominator)
    u=z.numerator
    n=abs(u)
    lam=1 if n%2 else 2
    assert n%2 or n%8==0
    assert Q*Q==z.denominator and gcd(n,Q)==1
    D=max(0,*b)-min(0,*b)
    X=[isqrt(Q*Q+u*a) for a in b]
    assert all(x*x==Q*Q+u*a for x,a in zip(X,b))
    result=Counter()
    for mask in range(1,1<<len(b)):
        js=[i for i in range(len(b)) if (mask>>i)&1]
        Y=prod(X[i] for i in js)*Q**(6-len(js))
        for sign in (1,-1):
            if (sign*Y-Q**6)%(n//lam):continue
            assert n**2 <= (5*D)**21
            g=[b[i] for i in js]
            e1,e2,e3=[sum(prod(t) for t in combinations(g,j)) for j in (1,2,3)]
            B16=(16*Q**6+8*e1*u*Q**4+2*(4*e2-e1**2)*u*u*Q*Q
                 +(8*e3-4*e1*e2+e1**3)*u**3)
            diff=8*(16*sign*Y-B16)
            assert diff%(n**4)==0
            result['equal' if diff==0 else 'unequal']+=1
    return result

def main():
    result=Counter()
    base=Path(__file__).resolve().parent
    with (base/'data/sextuples.csv').open() as f:
        for r in csv.DictReader(f):
            t=tuple(map(Fraction,r['entries'].split()))
            for n,i,b,z in remove_one(t):
                result.update(check(b,z))
    print("Signed relations on all deletions",dict(sorted(result.items())))
    extra=Counter()
    for n,Q in [(1,5),(-1,4),(8,7),(-8,9),(45,32),(9240,79),(-15015,526)]:
        roots=[i for i in range(2*abs(n)+100) if i!=Q and (i*i-Q*Q)%abs(n)==0]
        b=tuple((x*x-Q*Q)//n for x in roots[:6])
        assert len(b)==6 and gcd(*b)==1
        extra.update(check(b,Fraction(n,Q*Q)))
    print("Signed relations on seven constructed stars",dict(sorted(extra.items())))
if __name__=='__main__':
    main()
