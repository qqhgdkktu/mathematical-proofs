"""Finite comparison for Pauli variance, with a rational one-letter Gram test."""
from fractions import Fraction as F
from math import comb
from itertools import product
from pathlib import Path
import json
if not __debug__: raise RuntimeError("Run without -O")
def K(q):
    return 1/(16*(1-q))+9/(16*q)
def retention(p,q,n=5):
    assert 0<p<=q<F(3,4)
    s=(3-4*q)/(3-4*p)
    return (s*s*p/q)**n
def gram(p,q):
    # Three q-centred functions of one Pauli error. The distribution of
    # a letter after extra noise is the mixture s*delta_old+(1-s)*uniform.
    s=(3-4*q)/(3-4*p)
    def prob(r):return [1-r]+[r/3]*3
    P,Q=prob(p),prob(q)
    M=[[s*(i==j)+(1-s)/4 for j in range(4)] for i in range(4)]
    assert [sum(P[i]*M[i][j] for i in range(4)) for j in range(4)]==Q
    def dot(r,u,v):return sum(x*y*z for x,y,z in zip(r,u,v,strict=True))
    def norm(r,u):return dot(r,u,u)
    B=[[F(1)]*4,[0,1,-1,0],[0,1,1,-2],[-q,1-q,1-q,1-q]]
    T=[[sum(z*t for z,t in zip(row,b,strict=True)) for row in M] for b in B]
    for i,j in product(range(4),repeat=2):
        if i!=j:assert dot(Q,B[i],B[j])==dot(P,T[i],T[j])==0
    ratios=[norm(P,b)/norm(Q,a) for a,b in zip(B,T,strict=True)]
    m=retention(p,q,1)
    assert ratios==[1,m,m,m*(1-p)/(1-q)]
    assert 0<m<=ratios[-1]<=1
    assert min(a*b*c*d*e for a,b,c,d,e in product(ratios,repeat=5))==retention(p,q)
def oblique(q,n,t):
    # Hilbert-space cost for the uniform deletion of traceless operators.
    k=K(q)
    assert 0<t<1<k
    assert t*sum(comb(n,j)*(k-1)**j/(j*k-t) for j in range(1,n+1))<1
    # In L^2(nu), I minus the uniform average has squared singular values 0,1,1,K.
    P=[1-q,q/3,q/3,q/3]
    R=[1/(4*a)-1 for a in P]
    assert sum(a*r*r for a,r in zip(P,R))==k-1
    assert sum(a*(r-sum(R)/4)**2 for a,r in zip(P,R))==k*(k-1)
def verify(q,p,eta):
    gram(p,q)
    assert q-p==F(24,10**9)
    loss=1-retention(p,q)
    assert 0<loss<eta
    assert 1-retention(p-F(1,10**9),q)>eta
    assert 1/(5*K(q))>F("0.07634")
    oblique(q,5,F(56,1000))
    print("q =",q,"p =",p,"variance loss <=",float(loss),"reserve",float(eta-loss))
    print("uniform deletion checks PASS, 1/(5K) =",float(1/(5*K(q))))
    q3lo=F("0.22139222157712458061741315580171")
    q3hi=q3lo+F(1,10**32)
    # Equality on the embedded triple limits any common variance coefficient.
    cap=1-retention(q3lo,q,3)
    needed=1-retention(q3hi,q,5)
    assert 0<eta<cap<needed
    assert cap<F("0.002556") and needed>F("0.004218")
    print("single-price obstruction: cap <=",float(cap),"uniform transfer needs >=",float(needed))
    # An upper bound on the best orthogonal transition at the three-site root.
    r=(1-eta)/(1-eta+retention(q3lo,q))
    assert r<F("0.501067")
    print("R(q3) upper",float(r))
if __name__=="__main__":
    data=json.loads((Path(__file__).parent/"upper/certificate.json").read_text())
    q=F(data['q'])
    verify(q,q-F(24,10**9),F(data['eta']))
