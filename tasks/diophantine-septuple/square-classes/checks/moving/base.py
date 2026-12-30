from fractions import Fraction as Q
from math import isqrt,prod
from itertools import combinations
def sq(x):return x>=0 and all(isqrt(t)**2==t for t in (x.numerator,x.denominator))
def rt(x):
 assert sq(x)
 return Q(isqrt(x.numerator),isqrt(x.denominator))
class Seed:
 def __init__(self,a,b,c):
    self.abc=a,b,c
    self.A=A=(a*b,a*c,b*c)
    self.q=q=a*b*c
    self.s=s=rt(prod(x+1 for x in A))
    self.m=m=(3+2*sum(A)+sum(x*y for x,y in combinations(A,2)))/(2*s)
    self.k=k=s-m
    assert k*k==1+q*q and m*m==3+sum(A)
    self.P=Q(0),q
    self.S=Q(1),s
    assert self.add(self.S,self.S)==(1,-s)
 def add(self,P,R):
    if P is None:return R
    if R is None:return P
    x,y=P; z,v=R
    if x==z and y==-v:return None
    h=(y-v)/(x-z) if x!=z else sum((x+a)*(x+b) for a,b in combinations(self.A,2))/(2*y)
    u=h*h-x-z-sum(self.A)
    ans=(u,h*(x-u)-y)
    assert ans[1]**2==prod(u+t for t in self.A)
    return ans
 def trip(self,P):
    x,y=self.S
    return [P,self.add(P,(x,y)),self.add(P,(x,-y))]
 def elliptic(self,y):
    r=y/self.q
    m,s,k=self.m,self.s,self.k
    L=1+r
    a=-2*L+4*s*r*r*(m-k*r)/(L*L)
    b=L*L-4*s*r*r*(m-(s+k)*r)/L
    assert a*a-4*b==-16*s*s*r**3*prod(1-r*A for A in self.A)/L**4
    return a,b
def lifts(seed,y):
 assert y and y not in seed.abc and all(sq(1+y*v) for v in seed.abc)
 a,b=seed.elliptic(y)
 r=y/seed.q
 if not b:return
 yield '0',(a,b)
 for i,A in enumerate(seed.A):
    u=r*A
    H=1-u
    c=H*H+a*H+b
    assert H and c and sq(c)
    aa=-u*(a*H+2*b)
    bb=c*b*u*u
    assert aa*aa-4*bb==u*u*H*H*(a*a-4*b)
    yield 'ABC'[i],(aa,bb)
