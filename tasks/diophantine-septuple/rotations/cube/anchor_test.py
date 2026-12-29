"""Independent exact check of the first eight anchors and residues in anchors.log."""
from math import isqrt,gcd
from fractions import Fraction as Q
from functools import cache
def square(t):
 assert t>=0
 s=Q(isqrt(t.numerator),isqrt(t.denominator))
 assert s*s==t
 return s
def add(P,T,A):
 if P is None:return T
 if T is None:return P
 x,y=P;u,v=T
 if u==x and v==-y:return None
 slope=(3*x*x+2*(1+A)*x+A)/(2*y) if u==x else (v-y)/(u-x)
 z=slope*slope-1-A-u-x
 return z,slope*(x-z)-y
@cache
def point(u,v,h,k):
 assert u>v>4000000 and gcd(u,v)==1 and u*u+v*v==2*h*h
 a=Q(u,v);A=a*a
 P=Q(1),Q(2*h,v)
 R=None
 for bit in bin(k)[2:]:
    R=add(R,R,A)
    if bit=='1':R=add(R,P,A)
 x,y=R
 assert y*y==x*(x+1)*(x+A)
 m=square(x);assert m>0
 square((m*m+1)/2);square((1+(a/m)**2)/2)
 return x,y
count=0;seen=set()
for line in open('anchors.log'):
 name,*nums=line.split()
 assert name!='candidate'
 if name=='control':
    n,u,v,h,p,k,x,y=map(int,nums)
    U,V=point(u,v,h,k)
    def mod(t):return t.numerator*pow(t.denominator,-1,p)%p
    assert (mod(U),mod(V))==(x,y)
    assert pow(2*(1+x),(p-1)//2,p)<=1 and pow(2*(mod(Q(u,v)**2)+x),(p-1)//2,p)<=1
    count+=1;seen.add((n,k))
 if name=='remaining':
    t=list(map(int,nums));assert t[0]==50000*128*127//2 and t[-1]==0
    assert t==sorted(t,reverse=True)
print('exact points',len(seen),'checks',count,'anchors',len({n for n,k in seen}),'round without survivors',t.index(0))
assert count==435 and len(seen)==48
