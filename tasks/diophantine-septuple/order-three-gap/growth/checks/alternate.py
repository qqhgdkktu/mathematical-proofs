"""Audit over projective disks using coefficient substitutions and a product
constraint on a single unresolved factor. Reuses global equations, changes the local
algorithm and the squareclass coordinates. No Taylor derivatives are used.
"""
from itertools import product
from math import gcd
import joint
if not __debug__:raise RuntimeError('Enable assertions')
def code(n,p):
    n=int(n)
    assert n
    e=0
    while n%p==0:
        n//=p
        e^=1
    if p==2:
        # logs in basis -1, 5
        a,b={1:(0,0),7:(1,0),5:(0,1),3:(1,1)}[n%8]
        return [e,a,b]
    return [e,int(pow(n,(p-1)//2,p)==p-1)]
def shifted(coeffs,j,p):
    # Horner: coefficients of f(j+p*t), starting with the constant term.
    h=[coeffs[-1]]
    for t in reversed(coeffs[:-1]):
        h=[j*h[0]+t]+[p*h[i-1]+j*h[i]for i in range(1,len(h))]+[p*h[-1]]
    return h
def local(ff,c,p):
    width=3 if p==2 else 2
    unitmod=8 if p==2 else p
    d=len(ff)
    admissible=set()
    def descend(free,known,level):
        if len(free)>1 and level<60:
            for j in range(p):
                more={}
                bits=known.copy()
                for i,f in free.items():
                    if p!=2:
                        constant=0
                        for z in reversed(f):constant=(constant*j+z)%p
                        if constant:
                            bits[i]=code(constant,p)
                            continue
                    h=shifted(f,j,p)
                    # divide by the largest common even power of p
                    while all(t%(p*p)==0 for t in h):h=[t//(p*p)for t in h]
                    if h[0] and h[0]%(p*p) and all(t%(unitmod*(p if h[0]%p==0 else 1))==0 for t in h[1:]):
                        bits[i]=code(h[0],p)
                    else:more[i]=h
                descend(more,bits,level+1)
            return
        need=code(c,p)
        for t in known.values():need=[x^y for x,y in zip(need,t)]
        if not free and any(need):return
        for i in free:known[i]=[0]*width
        if free:known[min(free)]=need
        v=sum([known[i]for i in range(d)],[])
        admissible.add(tuple(v))
        # At a leaf the product determines at most one unresolved coordinate.
        assert len(free)<=1
    # Permit the full second chart, even when it overlaps the first.
    for fs in (ff,[f[::-1]for f in ff]):descend(dict(enumerate(fs)),{},0)
    # Include every common unit class on both charts.
    for a in range(1,width):
        for base in list(admissible):
            v=list(base)
            for j,f in enumerate(ff):
                if (len(f)-1)%2:v[j*width+a]^=1
            admissible.add(tuple(v))
    return admissible
if __name__=='__main__':
    joint.symbol=code
    joint.local_classes=local
    for i,j in joint.FRONT+joint.NEXT+joint.NEG+joint.QUART+joint.OCT+joint.TEN:joint.test(i,j)
    print("PASS")
