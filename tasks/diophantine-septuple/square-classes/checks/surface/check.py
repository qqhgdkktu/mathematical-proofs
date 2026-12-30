"""Replay in the Sage Python environment with cypari2 and SymPy."""
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt
from pathlib import Path

import sympy as sp
from cypari2 import Pari

X, Y = sp.symbols("X Y")
pairs = dict(z=(0, 1), o=(1, 1), r=((X-2*Y)**2, Y**2),
             s=((X+2*Y)**2, Y**2), f=(X**2-5*Y**2, X**2-Y**2),
             g=(3*Y**2-X**2, X**2+Y**2))
def det(i, j):
    a,b = pairs[i]
    c,d = pairs[j]
    return sp.expand(a*d-b*c)

for a,b in pairs.values():
    assert sp.gcd(a,b) == 1
triples = {}
for i,j,h in combinations(pairs,3):
    divisor = sp.gcd(det(i,j),det(i,h))
    if sp.total_degree(divisor):
        triples[i+j+h] = sp.factor(divisor)
assert triples == {"org":X-Y, "osg":X+Y}
for a in (-1,1):
    hits = {i+j for i,j in combinations(pairs,2) if det(i,j).subs({X:a,Y:1})==0}
    H = 'org' if a==1 else 'osg'
    assert hits == {i+j for i,j in combinations(H,2)}
assert sp.expand(det("r","g")-(X-Y)**4) == 0
assert sp.expand(det("s","g")-(X+Y)**4) == 0
assert sp.factor(det("r","s")) == -8*X*Y**3
contacts = sum(sp.total_degree(det(i,j)) for i,j in combinations(pairs,2)) + 2*len(pairs)
assert contacts == 52
blowups = 2 + contacts - 2*6
e = 2*(4+blowups) - 2*(len(pairs)+2)
K2 = 2*(2*3*1-2)
assert (e,K2)==(76,8)
degree_bound = 3*(e - 2) - K2 + 2 - 1
print("triple graphs",triples,"blowups",blowups,"Euler",e,"K^2",K2,"degree bound",degree_bound)

def square(t):
    return t>=0 and all(isqrt(i)**2 == i for i in (t.numerator,t.denominator))

p = Pari()
p.allocatemem(128*1024*1024,silent=True)
values = [Q(t) for t in Path(__file__).with_name("values.txt").read_text().split()]
assert len(values)==len(set(values))==109
for a in values:
    assert a>0 and a not in (1,3)
    k,r,s = a*a-1, (a-2)**2, (a+2)**2
    assert not square(2*k) and not square(k+2)
    u,v = k*(r-1),k*(s-1)
    assert u*v*(u-v)!=0
    E = p.ellinit([0,str(-u-v),0,str(u*v),0]).ellminimalmodel()[0]
    assert E.elltors()[0]==4 and E.ellrank()[1]==0, a
assert 2*len(values)>degree_bound+2
print("certified J fibres",len(values),"forced specializations",2*len(values),
      "maximum possible",degree_bound+2)
