"""Second round: all signed sums with l1 norm 1,3,5 on each of ten triples."""
import gmpy2 as g
from gmpy2 import mpq as Q
from itertools import combinations as choose, product
from collections import Counter
import csv,lzma
from controls import curve,canon
def sr(x):
    if x>=0 and g.is_square(x.numerator) and g.is_square(x.denominator):
        return Q(g.isqrt(x.numerator),g.isqrt(x.denominator))
def ok(v,u):
    x=1+u*v
    return x>=0 and g.is_square(x.numerator) and g.is_square(x.denominator)
def score(S):
    assert len(set(S))==len(S) and 0 not in S
    return sum(ok(t,v) for t,v in choose(S,2))
def vectors(bound=5):
    for i,j,h in product(range(-bound,bound+1),repeat=3):
        if (i,j,h)<=(0,0,0):continue
        if abs(i)+abs(j)+abs(h) in (1,3,5):yield i,j,h
vec=list(vectors())
def run(S):
    assert len(S)==5 and score(S)==10
    ext=set()
    near=set()
    total=0
    for A in choose(S,3):
        a,b,c=A
        F=lambda t:(1+a*t)*(1+b*t)*(1+c*t)
        p,q=[v for v in S if v not in A]
        add=curve(a*b*c,a*b+b*c+a*c,a+b+c)
        def multiples(v):
            P=(v,sr(F(v)))
            assert P[1] is not None
            T={0:None}
            for h in range(1,6):
                T[h]=add(T[h-1],P)
                T[-h]=None if T[h] is None else (T[h][0],-T[h][1])
            return T
        X,Y,Z=[multiples(t) for t in (Q(0),p,q)]
        memo={}
        for i,j,h in vec:
            if (i,j) not in memo:memo[i,j]=add(X[i],Y[j])
            P=add(memo[i,j],Z[h])
            if P is None or P[0] in S or not P[0]:continue
            u,v=P
            assert v*v==F(u)
            total+=1
            r=ok(u,p);s=ok(u,q)
            if r or s:
                assert all(ok(u,t) for t in A)
                if r and s:ext.add(u)
                else:near.add(u)
        R=sr((1+a*b)*(1+a*c)*(1+b*c))
        for t in (-1,1):
            u=a+b+c+2*a*b*c+2*t*R
            if u and u not in S:
                assert all(ok(u,z) for z in A)
                z=ok(u,p)+ok(u,q)
                if z==2:ext.add(u)
                if z==1:near.add(u)
    return total,ext,near
if __name__=='__main__':
    bank={canon(list(map(Q,r['entries'].split())))for r in csv.DictReader(lzma.open('sextuples.csv.xz','rt'))}
    print('vectors',len(vec),'sextuples',len(bank),flush=True)
    total=0;counts=Counter();E=set();nearsets=set();complete=set()
    for i,row in enumerate(open('extra5.tsv')):
        S=tuple(map(Q,row.split()))
        n,e,near=run(S)
        counts[len(e)]+=1
        total+=n
        for t in e:
            assert score(S+(t,))==15
            E.add(canon(S+(t,)))
        for t,u in choose(e,2):
            R=canon(S+(t,u))
            assert score(R) in (20,21)
            (complete if score(R)==21 else nearsets).add(R)
        for t,u in product(e,near):
            if ok(t,u):
                R=canon(S+(t,u));assert score(R)==20
                nearsets.add(R)
    print('input',sum(counts.values()),'histogram',sorted(counts.items()),'nondegenerate sums',total)
    print('distinct sextuples',len(E),'outside 4388',len(E-bank),'20/21',len(nearsets),'21/21',len(complete))
    for label,seq in [('outside',E-bank),('near',nearsets),('complete',complete)]:
        for t in sorted(seq):print(label,*t)
