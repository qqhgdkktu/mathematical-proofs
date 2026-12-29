"""Exact identities for a second diagonal ratio and the coupled elliptic tests."""
from fractions import Fraction as F
from math import isqrt
from itertools import combinations
import sympy as sp

def zero(f):
    assert sp.cancel(f) == 0, f

u,b,r,M,z,t,l = sp.symbols("u b r M z t l")
H = u**2+b**2
k0 = u**2*b**2/H
A0 = k0-1
m20 = A0*(u**2-1)*(b**2-1)
M20 = m20-A0
O0 = 1+m20+4*A0*k0
R = u**3*(b**2-1)/H
S = b**3*(u**2-1)/H
zero(R**2+S**2-O0)
zero(4*R**2*S**2*M20-4*k0**3*m20**2)
zero(M20-k0*((u**2*b**2-H)/(u*b))**2)
zero(R/S-((b/u)+(u**2*b**2-H)/(u*b))/(1+(b/u)*(u**2*b**2-H)/(u*b)))
zero(((u**2*b**2-H)/(u*b))*R/S-m20*u**4/(k0*b**2*(u**2-1)**2))
l2=(l+t)/(1+l*t)
zero((1-l2**2)*(1+l*t)**2-(1-l**2)*(1-t**2))
zero((1+t*t-(l2+1/l2)*t)*(1+t*t+(l+1/l)*t)-(1-t*t)**2)
print("Second-ratio identities passed")

k=r**2
A=k-1
m2=M**2+A
N=m2+1
q=2*r*M
O=N+4*A*k
D=M**2-4*A**2*k
L=-4*A*k
J=-M**2/A
q2=2*r**3*m2/M
f=k*m2*(z-L)/(A*z+M**2)
zero((O-f)*(A*z+M**2)-D*(N-z))
zero((O*f-q2**2)*(A*z+M**2)*M**2-k*m2*D*(N*z-q**2))
zero(f*f.subs(z,q*q/z)-q2**2)
zero(f.subs(z,q)-q2)
zero(O**2-q2**2-(M**2-r**2)**2*D/M**2)
zero(sp.diff(f,z)*(A*z+M**2)**2-k*m2*D)
print("Möbius map, branch sets, involutions and separation passed")

w=z+q*q/z
B=N+q*q/N
C=L+J
zero(L*J-q**2)
zero(N*(B-w)-(N-z)*(N*z-q**2)/z)
zero(A*(w-C)-(z-L)*(A*z+M**2)/z)
for e in [-1,1]:
    a=-A*(r+e*M)**4
    c=N*(2*A*r-e*M)**2
    zero(a+N*A*(B+e*2*q))
    zero(c+N*A*(C+e*2*q))
    zero(c-a-k*m2*O)
    X=-N*A*(w+e*2*q)
    y2=z*(N-z)*(N*z-q**2)*(z-L)*(A*z+M**2)
    zero((N*A)**2*y2*(z+e*q)**2/z**4-X*(X-a)*(X-c))
print("Genus-two quotient and both elliptic maps passed")

def mate(s):return frozenset(i^1 for i in s)
ch={frozenset(s)for s in combinations(range(6),4)}
fixed={s for s in ch if mate(s)==s}
paired={frozenset([s,mate(s)])for s in ch-fixed}
assert len(ch)==15 and len(fixed)==3 and len(paired)==6
assert sum(any(3 not in s for s in orbit) for orbit in paired)==4
assert {frozenset([2,3,4,1]),frozenset([2,3,5,1])}<=ch
print("Elliptic characters: 3 fixed, 6 interchanged pairs")

def square(x):
    return x>=0 and isqrt(x.numerator)**2==x.numerator and isqrt(x.denominator)**2==x.denominator

def model(s,t,K):
    a=2*s*t
    b=s*s-t*t
    c=s*s+t*t
    l=F(K**2-c**2,a*b)
    w=F(a,b)
    l2=(l+w)/(1+l*w)
    r=F(K,c)
    M=abs(r*l)
    A=r**2-1
    N=r**2+M**2
    D=M**2-4*A**2*r**2
    O=N+4*A*r**2
    assert square(N-1) and square(D)
    assert l2==F(b*(K*K-b*b),a*(K*K-a*a))
    assert square(O/(1+l2*l2))
    print("base",a,b,c,K,"ratios",l,l2,"strong",square(N),square(O))
    for e in [-1,1]:
        a=-A*(r+e*M)**4
        b=N*(2*A*r-e*M)**2
        for p in (5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103):
            if a.denominator*b.denominator%p==0:continue
            u=a.numerator*pow(a.denominator,-1,p)%p
            v=b.numerator*pow(b.denominator,-1,p)%p
            if u*v*(u-v)%p==0:continue
            order=1+sum(sum((y*y-x*(x-u)*(x-v))%p==0 for y in range(p)) for x in range(p))
            if order%3:
                print("sign",e,"good prime",p,"order",order,"rules out three-torsion")
                break
        else: raise AssertionError("no good reduction found")
if __name__=="__main__":
    model(40,9,861)
    model(221,8,8345)

# Product of the two Weierstrass Kummer images in the monic model.
t=[0,N,q*q/N,L,J]
d=-N*A
vec=[-A,A,-A*O,-A,-O], [N,N,O,N,N*O]
def monic_zero(x):
    # The discriminant D=M²−4A²k, m2=M²+A, k=r² and M² are squares on every base.
    x=sp.factor(x)
    num,den=sp.fraction(x)
    poly=sp.Poly(num*den,r,M)
    c,ff=sp.factor_list(poly)
    assert isqrt(abs(int(c)))**2==abs(c)
    test=sp.Poly(sp.sign(c),r,M)
    for f,n in ff:
        if n%2:test*=f
    assert any(sp.Poly(cand,r,M)==test for cand in [1,m2,D,D*m2]),(x,test)
for i,s in zip([2,4],vec):
    actual=[d*(t[i]-t[j]) if i!=j else 1 for j in range(5)]
    actual[i]=sp.prod(actual)
    for row,(a,b) in enumerate(zip(actual,s)):
        monic_zero(a/b)
for a,b,c in zip(*vec,[d,-d,d/N,d,d/A]):
    monic_zero(a*b/c)
print("Weierstrass squareclass table passed")
