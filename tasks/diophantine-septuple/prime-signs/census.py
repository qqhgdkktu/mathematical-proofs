"""Enumerate all extensions with a repeated projective product of two sign rows.

Python 3.11+. Only integers are used. The input is a self-contained subset of the
rStation 109 v2 table. No bound on the new rational is used.
"""
import csv
import sys
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import gcd,isqrt,lcm
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

HERE = Path(__file__).resolve().parent

def sieve(limit):
    marked = bytearray(b'\x01')*(limit+1)
    for p in range(2,isqrt(limit)+1):
        if marked[p]:
            marked[p*p::p] = b'\x00'*((limit-p*p)//p+1)
    return [p for p in range(2,limit+1) if marked[p]]

@lru_cache(maxsize=30000)
def divisors(n):
    assert 0 < n <= LIMIT**2
    ds = [1]
    for p in PRIMES:
        if p*p > n:
            break
        if n%p == 0:
            k = len(ds)
            while n%p == 0:
                n //= p
                ds.extend(p*d for d in ds[-k:])
    if n > 1:
        ds.extend(n*d for d in ds[:])
    return ds

def cost(t):
    counts = [len(divisors(abs(i-j))) for i,j in combinations(t,2)]
    return (sum(counts)**2-sum(x*x for x in counts))//2

def coefficients(a,b):
    return [(u*u,a+b,(abs(a-b)//u)**2) for u in divisors(abs(a-b))]

def common_roots(f,g):
    # f(r) = U r^2 - 2 S r + V. Use all nonzero rational roots.
    for U,S,V in f:
        for u,s,v in g:
            A,B,C = U-u,S-s,V-v
            if A == 0:
                if B == 0:
                    assert C != 0
                elif C:
                    yield C,2*B,U,S,V
                continue
            d = B*B-A*C
            if d<0 or (d & 15) not in (0,1,4,9):
                continue
            y = isqrt(d)
            if y*y == d:
                if B+y:
                    yield B+y,A,U,S,V
                if y and B-y:
                    yield B-y,A,U,S,V

def admissible(labels,p):
    # For primitive (m,d), test points on the affine chart d=1. The d=0
    # chart is represented separately by its leading coefficient.
    squares={x*x%p for x in range(p)}
    return [(x,y) for x in range(p) for y in squares
            if all((y+4*x*b)%p in squares for b in labels)]

def mask_index(forms,labels,p):
    # An index of all forms attaining each permitted pair (x,y) modulo p.
    points=admissible(labels,p)
    lookup={}
    bits={}
    for i,(U,S,V) in enumerate(forms):
        key=U%p,S%p,V%p
        if key not in lookup:
            a,b,c=key
            lookup[key]=[(-1,a)]+[(x,y) for x,y in points
                         if (a*x*x-2*b*x+c-y)%p==0]
        for pair in lookup[key]:
            bits[pair]=bits.get(pair,0)|(1<<i)
    # A union here, an intersection across different primes.
    match={}
    for key,pairs in lookup.items():
        w=0
        for pair in pairs:
            w|=bits[pair]
        match[key]=w
    return [match[U%p,S%p,V%p] for U,S,V in forms]

def solve(b):
    labels=(0,)+b
    forms=[]
    before=[]
    for i,j in combinations(labels,2):
        group=coefficients(i,j)
        before.extend([len(forms)]*len(group))
        forms.extend(group)
    work=cost(labels)
    assert sum(before)==work
    masks=[(1<<n)-1 for n in before]
    for p in (31,37,41,43,47,53,59,61,67,71):
        pm=mask_index(forms,labels,p)
        masks=[a&v for a,v in zip(masks,pm)]
        if sum(x.bit_count() for x in masks)<500:
            break
    survivors=sum(x.bit_count() for x in masks)
    hits=set()
    for f,word in zip(forms,masks):
        while word:
            bit=word&-word
            g=forms[bit.bit_length()-1]
            word-=bit
            for m,d,U,S,V in common_roots([f],[g]):
                scale=gcd(m,d)
                m,d=m//scale,d//scale
                h=m*d
                R2=U*m*m-2*S*h+V*d*d
                if R2<=0 or isqrt(R2)**2 != R2:
                    continue
                for a in b:
                    y=R2+4*h*a
                    if y<0 or isqrt(y)**2 != y:
                        break
                else:
                    hits.add(Fraction(4*h,R2))
    return work,survivors,hits

def normalize(ts):
    assert len(ts)==len(set(ts))==6 and all(ts)
    q=lcm(*(x.denominator for x in ts))
    v=tuple(int(x*q) for x in ts)
    g=gcd(*v)
    for i,j in combinations(v,2):
        x=q*q+i*j
        assert x>=0 and isqrt(x)**2==x
    return q,g,tuple(i//g for i in v)

def run():
    global PRIMES,LIMIT
    with open(HERE/'sample.csv') as f:
        rows=[(d['id'], d['in_72'], tuple(map(Fraction,d['entries'].split()))) for d in csv.DictReader(f)]
    data=[(idx,flag,t,*normalize(t)) for idx,flag,t in rows]
    LIMIT=1+isqrt(max(max(0,*b)-min(0,*b) for idx,flag,t,q,g,b in data))
    PRIMES=sieve(LIMIT)
    out=csv.writer(sys.stdout,lineterminator='\n')
    out.writerow(['id','in_72','q','g','delta','equations','after_sieve','repeats','extensions'])
    for idx,flag,t,q,g,b in data:
        work,n,hits=solve(b)
        repeats=sorted(z*q/g for z in hits if z*q/g in t)
        ext=sorted(z*q/g for z in hits if z*q/g not in t)
        out.writerow([idx,flag,q,g,max(0,*b)-min(0,*b),work,n,' '.join(map(str,repeats)),' '.join(map(str,ext))])
        sys.stdout.flush()

if __name__=='__main__':
    run()
