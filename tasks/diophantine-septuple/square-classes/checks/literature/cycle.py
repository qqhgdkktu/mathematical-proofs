"""Check the real sign choice in Luka Lasic's circular tuple construction."""
from fractions import Fraction as Q
from math import isqrt, prod
from itertools import combinations
from pathlib import Path
from lzma import open as xzopen
from csv import DictReader

def root(v):
    assert v >= 0
    z = Q(isqrt(v.numerator),isqrt(v.denominator))
    assert z*z == v
    return z

def check(a):
    assert len(set(a))==len(a)>=3 and 0 not in a
    r = [root(1+a[i-1]*x) for i,x in enumerate(a)]
    t = [(1-z)/x for z,x in zip(r,a)]
    P = prod(t)**2
    assert P==prod(abs(1-z)/(1+z) for z in r) and 0<P<1
    # F_0(F_1(...F_{m-1}(a_{m-1}))) = a_{m-1}, F_i(X)=t_i²X-2t_i.
    q=Q(0)
    for u in t[::-1]:
        q = u*u*q-2*u
    v=q/(1-P)
    for u,x,z in zip(t[::-1],a[::-1],r[::-1]):
        assert v==x and 1-v*u==z
        v=u*u*v-2*u
    assert v==a[-1]
    return P

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    print('zero-root triple P',check([Q(1),Q(-1),Q(24,25)]))
    groups=[{tuple(sorted((i,(i+d)%7))) for i in range(7)} for d in (1,2,3)]
    assert sum(map(len,groups))==21 and set.union(*groups)==set(combinations(range(7),2))
    print('three cycles cover',len(set.union(*groups)),'distinct edges')
    with xzopen(Path(__file__).resolve().parents[1]/'graph'/'sextuples.csv.xz','rt') as f:
        n=0
        for line in DictReader(f):
            check([Q(x) for x in line['entries'].split()])
            n+=1
        print('sextuple cycles, one given order per row',n)
    n=0
    for line in (Path(__file__).resolve().parents[1]/'graph'/'samples.tsv').read_text().splitlines():
        a = list(map(Q,line.split()[1:]))
        m=0
        for d in (1,2,3):
            c=[a[d*i%7] for i in range(7)]
            try:
                for i,x in enumerate(c):root(1+x*c[i-1])
            except AssertionError:
                continue
            check(c)
            m+=1
        assert m==2
        n+=m
    print('complete cycles in 20/21 samples',n)
