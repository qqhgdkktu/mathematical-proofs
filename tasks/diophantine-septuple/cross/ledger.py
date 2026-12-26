"""Finite reduction for the sextuple catalogue. Uses exact arithmetic."""
from collections import Counter
import csv
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations as choose
from math import isqrt, prod
from pathlib import Path
import sys
import sympy as sp

Z = sp.Symbol("Z")
DIGEST = "d10995b7a9c7158d4530970ab25bce1da10957dc8c75fff2da132891b2ac6496"


def square(z):
    n = z.numerator*z.denominator
    return n >= 0 and isqrt(n)**2 == n


def root(z):
    assert square(z)
    return Q(isqrt(z.numerator*z.denominator), z.denominator)


def regular(Q4):
    a = sum(Q4)
    b = sum(x*y for x,y in choose(Q4,2))
    c = sum(prod(t) for t in choose(Q4,3))
    d = prod(Q4)
    H, K, C = a*(1+d)+2*c, (1-d)**2, a*a-4*(1+b+d)
    if K:
        D = root(H*H-K*C)
        return {(H+D)/K,(H-D)/K}
    if H:
        return {C/(2*H)}
    assert C
    return set()


def secant(T, x, y):
    a,b,c = T
    k, t, s = a*b*c, a*b+a*c+b*c, a+b+c
    return ((x-y)**2, -2*(k*x*y*(x+y)+2*t*x*y+s*(x+y)+2),
            (k*x*y-s)**2-4*(k*(x+y)+t))


def value(P, v):
    return P[0]*v*v + P[1]*v + P[2]


def resultant(P, Q):
    a,b,c = P
    d,e,f = Q
    return (a*f-c*d)**2 - (a*e-b*d)*(b*f-c*e)


def double(T,z):
    a,b,c = T
    k,s,t = a*b*c, a+b+c, a*b+a*c+b*c
    v = k*z
    return (v*v-k*s)**2-4*k*k*(2*v+t), 4*(v+a*b)*(v+a*c)*(v+b*c)


def check(src):
    assert sha256(src.read_bytes()).hexdigest()==DIGEST
    C, freq = Counter(), Counter()
    seen = set()
    for rec in csv.DictReader(src.open(newline="")):
        name = rec['id']
        assert name == f"S{len(seen):04}"
        B = tuple(sorted(map(Q,rec['entries'].split())))
        assert len(B)==len(set(B))==6 and 0 not in B

        assert B not in seen
        seen.add(B)

        def extend(z):
            return z and z not in B and all(square(1+t*z) for t in B)

        def eliminate(kind, expression):
            C[kind]+=1
            A,_=sp.cancel(expression).as_numer_denom()
            poly=sp.Poly(A,Z,domain=sp.QQ)
            assert not poly.is_zero,(kind,name,'identical')
            C[kind+'.deg'+str(poly.degree())]+=1
            for z in sp.polys.polytools.ground_roots(poly):
                r=Q(int(z.p),int(z.q))
                C[kind+'.roots']+=1
                assert not extend(r),(kind,name,r)

        roots={}
        for d,e in choose(B,2):
            roots[d,e]=roots[e,d]=root(1+d*e)
            if d*e>0:
                C['like']+=1
                hits=sum(square((1-w/d)*(1-w/e)) for w in B if w!=d and w!=e)
                assert hits<2
                C['like.hit']+=hits
        for quartet in choose(B,4):
            for z in regular(quartet):
                C['reg']+=1
                assert not extend(z)
        for d in B:
            assert not extend(-1/d)
            hits=tuple(a for a in B if a!=d and square(1-a/d))
            C['hits'+str(len(hits))]+=1
            for H in choose(hits,2):
                T=(*H,Z)
                for x,y in choose(sorted(set(B)-{d}-set(H)),2):
                    eliminate('fgT',resultant(secant(T,x,y),secant(T,d,-1/d)))
            for T in choose(hits,3):
                x,y=sorted(set(B)-{d}-set(T))
                for u in (x,y):
                    eliminate('fgP',resultant(secant(T,u,Z),secant(T,d,-1/d)))
                eliminate('fgE',resultant(secant(T,x,y),secant(T,d,-1/d)))
            if -1/d in B:
                x=-1/d
                for H in choose(sorted(set(B)-{d,x}),2):
                    T=(*H,Z)
                    num,den=double(T,x)
                    for y in sorted(set(B)-{d,x}-set(H)):
                        a,b,c=secant(T,x,y)
                        eliminate('dupT',a*num**2+b*num*den+c*den**2)
                for T in choose(sorted(set(B)-{d,x}),3):
                    num,den=double(T,x)
                    if den:
                        v=num/den
                        y,=set(B)-{d,x}-set(T)
                        eliminate('dupP',value(secant(T,x,Z),v))
                        eliminate('dupE',value(secant(T,x,y),v))
        eq=0
        for T in choose(B,3):
            a,b,c=T
            k=a*b*c
            t=a*b+a*c+b*c
            other=sorted(set(B)-set(T))
            us={x:prod(roots[x,r] for r in T) for x in other}
            for x,y in choose(other,2):
                d,=set(other)-{x,y}
                L=((us[x]+us[y])/(x-y))**2-t-k*(x+y)
                C["known"]+=1
                if L==1:
                    eq+=1
                    assert not square(d*prod(d-r for r in T))
                    continue
                C["above" if L>1 else "below"]+=1
                if square(1-L):
                    eliminate("fgZ",value(secant(T,Z,-1/Z),L))
                if square(d*prod(d-r for r in T)):
                    eliminate("ggZ",value(secant(T,-1/d,-1/Z),L))
        freq[eq]+=1
        print(name,eq,210-eq)
    print("summary",sorted(freq.items()))
    for key in sorted(C):print(key,C[key])
    assert len(seen)==4388

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check(Path(sys.argv[1]))
