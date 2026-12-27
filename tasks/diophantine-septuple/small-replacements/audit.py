"""Cross-check every candidate and cited obstruction without importing orbit.py."""
from fractions import Fraction as Q
from math import gcd,isqrt,prod
from functools import lru_cache
import csv

def height(x):return max(x.denominator,abs(x.numerator))

@lru_cache(None)
def kernel(x):
    p,g=2,1
    while p*p<=x:
        while x%(p*p)==0:x//=p*p
        if x%p==0:x//=p;g*=p
        p+=1
    return g*x

def roots(A,H):
    a,b=A.as_integer_ratio()
    for d in range(1,H+1):
        m=kernel(d*b)
        for u in range(isqrt((b*d+abs(a)*H)//m)+1):
            n,e=divmod(m*u*u-b*d,a)
            if not e and n and abs(n)<=H and gcd(n,d)==1:yield Q(n,d)

def good(x,y):
    v=1+x*y
    return v>=0 and all(isqrt(k)**2==k for k in v.as_integer_ratio())

def eligible(A):
    a,b,c=sorted(A,key=height)
    # Any replacement works with at least one of the first two anchors.
    return {w for x in (a,b) for w in roots(x,height(a)) if w not in A
            and sum(good(t,w) for t in A)>=2}

def value(x,p):return x.numerator*pow(x.denominator,-1,p)%p

@lru_cache(None)
def orbits(A,p):
    assert 5<=p<=499 and all(p%d for d in range(2,p))
    a,b,c=[value(z,p) for z in A]
    K=a*b*c%p
    l=[a*b%p,b*c%p,c*a%p]
    assert len(set(l))==3 and K and p-1 not in l
    gal={i*i%p for i in range(p)}
    points={None}
    for x in range(p):
        for y in range(p):
            if (y*y-prod(x+t for t in l))%p==0:points.add((x,y))
    S=next(P for P in points if P and P[0]==1)
    def advance(P):
        if P is None:return S
        x,y=P;u,v=S
        if x==u and y!=v:return None
        if P==S:
            lam=(3+2*sum(l)+l[0]*l[1]+l[1]*l[2]+l[0]*l[2])*pow(2*v,-1,p)
        else:lam=(y-v)*pow(x-u,-1,p)
        r=(lam*lam-x-u-sum(l))%p
        return (r,(lam*(u-r)-v)%p)
    assert advance(advance(S)) is None
    ans=[]
    while points:
        P=points.pop()
        R=advance(P)
        U=advance(R)
        assert advance(U)==P
        points.remove(R)
        points.remove(U)
        vals=tuple(None if X is None else X[0]*pow(K,-1,p)%p for X in (P,R,U))
        if all((t is None and all(a*v%p in gal for v in (a,b,c))) or
               (t is not None and all((1+t*v)%p in gal for v in (a,b,c))) for t in vals):
            ans.append(vals)
    return ans

def check(A,w,p,threshold):
    v=value(w,p)
    assert v
    for triple in orbits(A,p):
        hits=0
        for t in triple:
            u=v*value(A[0],p) if t is None else 1+v*t
            hits+=pow(u,(p-1)//2,p) in (0,1)
        assert hits<threshold

def main():
    rows=list(csv.DictReader(open('bounds.csv')))
    certs=list(csv.DictReader(open('witnesses.csv')))
    assert len(rows)==355 and len(certs)==449
    for i,r in enumerate(rows,1):
        A=tuple(Q(r[j]) for j in 'abc')
        assert str(i)==r['row']
        C=eligible(A)
        W=[s for s in certs if s['row']==str(i)]
        assert len(W)==len(C)==int(r['initial']) and C=={Q(s['candidate']) for s in W}
        slots=set()
        free=0
        for s in W:
            w=Q(s['candidate'])
            misses=[i for i,x in enumerate(A,1) if not good(x,w)]
            assert misses==([int(s['miss'])] if int(s['miss']) else [])
            p2,p3=int(s['p_below_two']),int(s['p_below_three'])
            if p3:check(A,w,p3,3)
            if p2:check(A,w,p2,2)
            if misses:
                if not p3:slots.update(misses)
            elif not p3:
                slots.update((1,2,3))
                free=3
            elif not p2:free+=1
        assert int(r['bound'])==len(slots)+min(free,3)
    print('Independent square-root enumeration and elliptic group orbits agree on all 355 rows.')

if __name__=='__main__':
    assert __debug__
    main()
