"""Twist specialisation. Descent routines adapted from Paper 309 (descent.py)."""
from itertools import product, permutations
from fractions import Fraction as Q
from math import gcd, prod, isqrt
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Enable assertions")

@lru_cache(None)
def primes(n):
    assert n
    n = abs(n)
    out = []
    p = 2
    while p*p <= n:
        if n%p == 0:
            out.append(p)
            while n%p == 0:
                n //= p
        p += 1 if p == 2 else 2
    if n > 1:
        out.append(n)
    return tuple(out)

def split(n,p):
    assert n
    a = 0
    while n%p == 0:
        n //= p
        a += 1
    return a,n

def sq(q):
    z=q.numerator*q.denominator
    return z>=0 and isqrt(z)**2 == z

def core(n):
    return (1 if n>0 else -1)*prod(p for p in primes(n) if split(n,p)[0]%2)

@lru_cache(None)
def local_class(n,p):
    d,m=split(n,p)
    if p==2:
        return 4*(d%2)+(m%8-1)//2
    return 2*(d%2) + int(pow(m,(p-1)//2,p)!=1)

def torsion(roots):
    classes={(1,1,1)}
    for i,x in enumerate(roots):
        c=[core(x-y) if y!=x else 1 for y in roots]
        c[i]=core(prod(c))
        classes.add(tuple(c))
    return classes

def local_image(roots,p):
    # For split E, E(Qp)/2E(Qp) has order 4 |2|_p^{-1}.
    need=8 if p==2 else 4
    def code(t):return tuple(local_class(m,p) for m in t)
    image={code(t) for t in torsion(roots)}
    witnesses=[]
    for exponent,centre,m in product(range(0,16),roots,range(1,2*p+8)):
        if len(image)==need:break
        x=centre+m*p**exponent
        if x in roots:continue
        c=code([x-z for z in roots])
        if c[0]^c[1]^c[2] or c in image:continue
        witnesses.append(x)
        image |= {tuple(a^b for a,b in zip(c,t)) for t in image}
    assert len(image)==need,(p,image)
    return image,witnesses

def check():
    a=4
    k,h=a*a-1,a*a+1
    D=-a**4+6*a*a-1
    u,v=D*h*(k-4),D*k*(2-k)
    roots=(u,0,v)
    assert roots==(-30107,0,31395)
    classes=[-1,2,a-1,a+1,a*a-5,a*a-3,h,a**4-4*a*a-1,a*a-2*a-1,a*a+2*a-1]
    assert classes==[-1,2,3,5,11,13,17,191,7,23] and all(primes(p)==(p,) for p in classes[1:])
    print('A =',a,'roots =',roots,'independent =',classes)
    support=[set(primes(prod(x-y for y in roots if x!=y))) for x in roots]
    bad=sorted(set.union(*support,{2}))
    # Real condition and finite support, enforcing square product at each prime.
    candidates={(1,1,1),(1,-1,-1)}
    for p in bad:
        choices=[v for v in [(1,1,1),(1,p,p),(p,1,p),(p,p,1)]
                 if all(i==1 or p in S for i,S in zip(v,support))]
        candidates={tuple(x*y for x,y in zip(c,t)) for c in candidates for t in choices}
    print('initial',len(candidates))
    for p in bad:
        image,w=local_image(roots,p)
        candidates={t for t in candidates if tuple(local_class(c,p) for c in t) in image}
        print('p',p,'extra local x',w,'remaining',len(candidates))
    assert len(candidates)==8 and len(torsion(roots))==4
    x,y=Q(D*k*h,a*a),Q(D**2*k*k*h,a**3)
    assert y*y==x*(x-u)*(x-v)
    cl=tuple(core(t.numerator*t.denominator) for t in (x-u,x,x-v))
    assert cl in candidates and cl not in torsion(roots)
    print("non-torsion class",cl)
    bound=0
    for p in (19,29,31,37,41,43,47,53,59,61,67,71,73,79):
        if p in bad:continue
        n=1+sum(sum((yy*yy-xx*(xx-u)*(xx-v))%p==0 for yy in range(p)) for xx in range(p))
        print('good reduction',p,n)
        bound=gcd(bound,n)
        if bound==4:break
    assert bound==4
    lam=(3*x*x-2*(u+v)*x+u*v)/(2*y)
    x2=lam*lam+u+v-2*x
    y2=lam*(x-x2)-y
    x3=((y2-y)/(x2-x))**2+u+v-x2-x
    b=x3/(D*k*h)
    J=k*(b-1)*(b-(a-2)**2)*(b-(a+2)**2)
    def mod(t):return t.numerator*pow(t.denominator,-1,37)%37
    print("b(3Q), J/D mod 37",mod(b),mod(J/D))
    assert mod(b)==27 and mod(J/D)==31 and pow(31,18,37)==36
    print("PASS")
if __name__=="__main__":check()
