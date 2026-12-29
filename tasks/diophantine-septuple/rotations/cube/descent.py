"""Simultaneous descent on seven twists without precomputed rational points."""
from functools import lru_cache, cache
from itertools import product,combinations
from math import gcd,isqrt,prod
from fractions import Fraction as Q
import sys
if not __debug__: raise RuntimeError('Assertions required')

@cache
def factors(D):
    n=D
    ps=[]
    p=3
    while p*p<=n:
        if n%p==0:
            n//=p
            ps.append(p)
            assert n%p
        p+=2
    if n>1:ps.append(n)
    assert D>1 and D%2 and all(p%8 in (1,7) for p in ps)
    return tuple(ps)

@cache
def norm(p):
    for j in range(p+1):
        a=isqrt(p+2*j*j)
        if a*a-2*j*j==p:return a,j
    raise ArithmeticError(p)

@cache
def constants(D):
    c,d=1,0
    for p in factors(D):
        e,f=norm(p)
        c,d=c*e+2*d*f,c*f+d*e
    a,b=c+2*d,c+d
    assert 2*b*b-a*a==D==c*c-2*d*d
    return a,b,c,d

def sc(x,p):
    assert x
    bit=0
    while x%p==0:
        bit^=1
        x//=p
    if p==2:return 8*bit+x%8
    return 2*bit+int(pow(x,(p-1)//2,p)!=1)

def pair(A,B,p):
    return sc(A,p),sc(B,p)

@cache
def bad(D,p,split=False):
    a,b,c,d=constants(D)
    out=set()
    details={}
    if p==2:
        # W=1, X odd. One sign of each tangent has v2=1.
        N=64
        roots={}
        for i in range(N):roots.setdefault(2*i*i%N,[]).append(i)
        def alt(v):return v-D if (v-D)%4 else 2*(v+D)
        for X in range(1,N,2):
            for Y in roots.get((X*X-D)%N,()):
                for Z in roots.get((X*X+D)%N,()):
                    assert (Z-Y)%2
                    A=alt(2*b*Z-a*X)
                    B=alt(c*X-2*d*Y)
                    v=pair(A*(Z-Y),B*(Z-Y),2)
                    out.add(v)
                    details.setdefault(v,set()).add((Z+Y)*pow(Z-Y,-1,N)%N)
    else:
        s=next(x for x in range(1,p) if (x*x-2)%p==0)
        for X in (s,-s):
            for Y in (1,-1):
                # signs at Z=1, W=0, equivalent to all W in Z_p
                A=2*b-a*X
                if A%p==0:A=2*D*(2*b+a*X)
                B=c*X-2*d*Y
                if B%p==0:B=2*D*(c*X+2*d*Y)
                den=2 if Y==-1 else 2*D
                v=pair(A*den,B*den,p)
                out.add(v)
                details.setdefault(v,set()).add(0 if Y==-1 else p)
    return details if split else frozenset(out)

def divs(ps):
    V=[1]
    for p in ps:V.extend([p*x for x in V])
    return V

@cache
def classes(D):
    ps=factors(D)
    group=tuple((p,bad(D,p)) for p in (2,)+ps)
    return tuple((A,B) for A in divs(ps[1:]) for B in divs((2,)+ps)
                 if all(pair(A,B,p) in L for p,L in group))

def sym(A,B,D):
    # X, Y, Z sign changes generate these transformations
    for e in (1,2):
        for f in (1,D):
            for g in (1,-D):
                yield A*e*f,B*e*g

@cache
def field(q):
    sq={}
    for i in range(q):sq.setdefault(i*i%q,[]).append(i)
    return sq

@lru_cache(12000)
def direct(D,q):
    C=tuple((A*e,B) for A,B in classes(D) for e in (1,D))
    if q==2 or D%q==0:
        V=bad(D,q,True)
        return tuple(frozenset(V.get(pair(A,B,q),())) for A,B in C)
    sq=field(q)
    a,b,c,d=constants(D)
    def bits(x,y):
        assert x%q and y%q
        return 2*int(x%q in sq)+int(y%q in sq)
    pools=[set() for _ in range(4)]
    def emit(X,Y,Z,W):
        A=2*b*Z-a*X
        B=c*X-2*d*Y
        def tan(v):return v-D*W if (v-D*W)%q else 2*(v+D*W)
        den=Z-Y if (Z-Y)%q else D*(Z+Y)
        p=bits(tan(A)*den,tan(B)*den)
        r=(Z+Y)*pow(Z-Y,-1,q)%q if (Z-Y)%q else q
        pools[p].add(r)
    for X in range(q):
        for Y in sq.get((X*X-D)*((q+1)//2)%q,()):
            for Z in sq.get((X*X+D)*((q+1)//2)%q,()):
                emit(X,Y,Z,1)
    for X in sq.get(2,()):
        for Y in (-1,1):emit(X,Y,1,0)
    return tuple(frozenset(pools[bits(A,B)]) for A,B in C)

@lru_cache(12000)
def options(D,q):
    R=direct(D,q)
    return tuple(r|s for r,s in zip(R[::2],R[1::2]))

def primes(K):
    return [p for p in range(3,K+1,2) if all(p%i for i in range(3,isqrt(p)+1,2))]
