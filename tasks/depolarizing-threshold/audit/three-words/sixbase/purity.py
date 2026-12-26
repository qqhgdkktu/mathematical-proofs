"""Exact one-site purity signatures of the saved six-site rays (binary64 inputs).

The sorted signatures are necessary invariants of LU + site permutations.
Different signatures can also just reflect small numerical perturbations.
"""
from pathlib import Path
import numpy as np
from fractions import Fraction as F
import hashlib, json, sys

if not __debug__: raise RuntimeError("Enable assertions")
base=Path(__file__).resolve().parent
cache=base/'reference-purities.json'

def integers(x):
    assert x.dtype==np.complex128 and x.shape==(64,) and np.all(np.isfinite(x))
    parts=[v.as_integer_ratio() for v in x.copy().view(np.float64)]
    d=max(y for _,y in parts)
    a=[int(num)*(d//int(k)) for num,k in parts]
    r,s=a[::2],a[1::2]
    n=sum(v*v for v in a)
    assert n>0
    return r,s,n

def key(x):
    r,s,n=integers(x)
    out=[]
    for i in range(6):
        b=1<<i
        inds=[j for j in range(64) if not j&b]
        aa=sum(r[j]**2+s[j]**2 for j in inds)
        re=sum(r[j]*r[j+b]+s[j]*s[j+b] for j in inds)
        im=sum(s[j]*r[j+b]-r[j]*s[j+b] for j in inds)
        p=F(aa**2+(n-aa)**2+2*(re**2+im**2),n*n)
        assert F(1,2)<=p<=1
        out.append(p)
    return tuple(sorted(out))

def max_purity(x):
    # All unordered nontrivial cuts are represented by subsets of the low five bits.
    r,s,n=integers(x)
    best=0
    for A in range(1,32):
        if A.bit_count()>3:A^=63
        row=[j for j in range(64) if j&A==j]
        col=[j for j in range(64) if j&A==0]
        assert len(row)*len(col)==64
        tr2=0
        for i in row:
            for j in row:
                if i<j:continue
                re=sum(r[i|b]*r[j|b]+s[i|b]*s[j|b] for b in col)
                im=sum(s[i|b]*r[j|b]-r[i|b]*s[j|b] for b in col)
                tr2+=(1 if i==j else 2)*(re**2+im**2)
        assert 0<tr2<=n**2
        best=max(best,tr2)
    return F(best,n*n)
