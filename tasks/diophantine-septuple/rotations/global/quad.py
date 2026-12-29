"""Fourth-power classes for the proof through the prime 19."""
from laws import chi,gaussian
from math import isqrt,prod
from functools import lru_cache
from itertools import product


S=[5,13,17]
I=[3,7,11,19]
P=[2,3,7,11,5,13,17,19]
def mul(x,y):
 a,b=x;c,d=y
 return a*c-b*d,a*d+b*c
def norm(x):return x[0]**2+x[1]**2
def conj(x):return x[0],-x[1]
def sf(d):return prod(p for p in P if valuation(d,p)[0]%2)
def valuation(x,p):
 assert x
 e=0
 while x%p==0:x//=p;e+=1
 return e,x
def red(d):
 for p in P:
    if d%p**4==0:d//=p**4
 return d
def ideal(p):
 yield 1,0
 if p in I:yield p,0;return
 if p==2:
    yield 1,1
    yield 2,0
    return
 a,b,_=gaussian(p)
 z=a,b
 for e in range(1,4):
    yield z
    yield conj(z) if e%2 else (p,0)
    z=mul(z,(a,b))
def reps():
 from functools import reduce
 for L in product([(0,1),(1,0)],*(ideal(p) for p in P)):
    yield reduce(mul,L)
def possible2(a,b):
 # u+iv with exactly one odd coordinate reduces to 1+2ti or its rotation.
 # Both odd adds a factor (1+i)^4=-4.
 def good(w):return not w or valuation(w,2)[0]%2==0 and valuation(w,2)[1]%8 in (1,7)
 for t in range(32):
    v=2*t;w=a*(1-6*v*v+v**4)-4*b*v*(1-v*v)
    if w%16==0 or good(w%64):return True
 return False
@lru_cache(None)
def dyadic(a,b):return possible2(a,b)
@lru_cache(None)
def inert(a,b,p):
 return a==0 or any((a*(1-6*t*t+t**4)-4*b*t*(1-t*t))%p==0 for t in range(p))
@lru_cache(None)
def ip(p):
 a,b,r=gaussian(p)
 v=r
 for i in range(2,8):v=(v-(v*v+1)*pow(2*v,-1,p**i))%p**i
 return v
def split(a,b,p):
 h=ip(p)
 u,v=a+b*h,a-b*h
 assert u and v
 i,x=valuation(u,p);j,y=valuation(v,p)
 if i%2==0 and not chi(2*x,p) or j%2==0 and not chi(2*y,p):return True
 if (i-j)%4:return False
 if not i%2:return True
 return pow((-x*pow(y,-1,p))%p,(p-1)//4,p)==1
def local(G):
 a,b=G
 # cancel every common rational square
 for p in P:
    if a%(p*p)==b%(p*p)==0:a//=p*p;b//=p*p
 if not dyadic(a%64,b%64):return False
 for p in I:
    if a%p==b%p==0 and not inert(a//p%p,b//p%p,p):return False
 d=a*a+b*b
 for p in S:
    if d%p==0 and not split(a,b,p):return False
 return True
def vertices():
 return [x for x in reps()if norm(x)!=1 and local(x)]
