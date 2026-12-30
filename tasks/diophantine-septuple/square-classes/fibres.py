"""Selmer's chart and its map to the third orientation. Run in the package root."""
from fractions import Fraction as Q
from pathlib import Path
from sympy import QQ
from sympy.polys.fields import field
assert __debug__
K,m,h=field('m,h',QQ)
d=2*m*h-m*m+1
v3=(m*h**2+m*m+m+1)/d
v1=v3-h
v2=(m*m*(h+1)**2+4*m+(h-1)**2)/(2*d)
t=((m-1)*h+m+1)*((m+1)*h+m-1)/(2*d)
def check(z):
    assert not z
check(v3**2-v1**2-1-2*t)
check(v2**2-v3**2-t*t+1)
check(v3-v2-(1+t)*(1-m)/(1+m))
a=(1-m)/(1+m)
b=(((v3+v2)/(1+t))**2)
k=a*a-1
rho=1+t*t-v1**2
check(k*(b-1)+4-4*rho/(1+t)**2)
check((k+2)*(b+1)-4-4*v1**2/(1+t)**2)
J=k*(b-1)*(b-(a-2)**2)*(b-(a+2)**2)
check(J-64*(1-v1**2)*(v1**2-t**2)*(v3**2-1)/(1+t)**6)
print("symbolic identities verified")
p=Path("checks/anchor")
A=set()
for line in (p/'rows100000').read_text().splitlines():
    x,y,z,D,u,w,v,_=map(int,line.split())
    for i,j,c in [(w,u,x),(v,u,y),(v,w,z)]:
        A.update([Q(i-j,c),Q(i+j,c)])
assert len(A)==559
A.update(Q(i,j) for i in range(1,101) for j in range(1,101) if i>3*j)
assert len(A)==1538 and min(A)>0 and 1 not in A
M={(1-e*a)/(1+e*a) for a in A for e in (-1,1)}
assert len(M)==3076 and {abs((1-m)/(1+m)) for m in M}==A
for pair in [(Q(7,12),Q(-6,17)),(Q(14,23),Q(-11,30)),(Q(15,43),Q(-13,51))]:
    assert set(pair)<=M
    print(*(str(x)+' -> '+str((1-x)/(1+x)) for x in pair))
print(len(A),'absolute parameters',len(M),'signed chart labels')
