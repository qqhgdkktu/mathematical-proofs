"""Abscissae of possible torsion on the thirty-five elliptic quotients."""
from sage.all import QQ,PolynomialRing,lcm
from itertools import combinations
from math import prod
from collections import Counter
import sys
R=PolynomialRing(QQ,'a');a=R.gen();K=R.fraction_field()
B=PolynomialRing(K,'b');b=B.gen()
k=a*a-1
roots=list(map(K,[0,1-4/k,4/(k+2)-1,1,(a-2)**2,(a+2)**2]))
def odds(q):
    assert q
    v=K(q)
    f=v.numerator()*v.denominator()
    T={t.monic() for t,j in f.factor() if j%2}
    if f.degree()%2:T.add(a**0)
    return T
def branch(f):
    n=f.degree()
    layers=[(-1)**n*f(t)/f.leading_coefficient() for t in roots]
    norms=[layers[0], k**n*layers[1],(k+2)**n*layers[2], k**n*prod(layers[3:])]
    loc=set().union(*(odds(g)for g in norms))
    return sum(max(1,t.degree())for t in loc)
def formulas(ids,branch_values=roots):
    pts=[branch_values[i]for i in ids if i!=6]
    if 6 in ids: x,y=b,B.one()
    else:
        e=pts.pop()
        x,y=B.one(),b-e
        pts=[1/(t-e)for t in pts]
    z,g,j=pts;x=x-z*y;u,v=g-z,j-z
    def dup(x,y):
        return (x*x-u*v*y*y)**2,4*x*y*(x-u*y)*(x-v*y)
    for label in ('4','8'):
        for t,h,r in [(0,u,v),(u,0,v),(v,0,u)]:
            yield label,(x-t*y)**2-(t-h)*(t-r)*y*y
        if label=='4':x,y=dup(x,y)
    yield '36',3*x**4-4*(u+v)*x**3*y+6*u*v*x**2*y**2-u**2*v**2*y**4
P=PolynomialRing(QQ,2,names=('A','B'));A,C=P.gens()
def factors(h):
    den=lcm([c.denominator()for c in h.list()])
    T=sum(P(R(c*den)(A))*C**i for i,c in enumerate(h.list()))
    fac=T.factor()
    assert fac.value()==T
    for t,j in fac:
        if t.degree(C)<1:continue
        f=sum(K(cc)*a**r*b**s for (r,s),cc in t.dict().items())
        yield f.monic(),j

def stats():
    counts=Counter()
    for ids in combinations(range(7),4):
        lab=''.join('bFG1rsI'[i]for i in ids)
        group=[]
        for tag,h in formulas(ids):
            assert h
            fs=list(factors(h))
            assert prod(f**j for f,j in fs)==h.monic()
            for f,mul in fs:
                d=f.degree()
                N=branch(f)
                exceptional=N<=4
                if exceptional:
                    assert lab=='FGrs' and tag=='4' and f==b-1/a**2 and N==4
                group.append((tag,d,N,'b=1/A^2' if exceptional else 'genus>1'))
                counts[(tag,exceptional)]+=1
        for line in sorted(group):print(lab,*line)
    print(sorted(counts.items()))
    assert counts=={('36',False):144,('8',False):120,('4',False):116,('4',True):1}
if __name__=='__main__':stats()
