"""Diagnostic, separate from the exact proof. Enumerate Pauli words and check
the variance identity, the single-output costs and the orthogonal split."""
from pathlib import Path
import numpy as np
from itertools import product
from transfer import F, K, retention
from six.schur import phi, unit

def test(rng,n,p,q):
    d=2**n
    def rand(*shape):
        return rng.standard_normal(shape)+1j*rng.standard_normal(shape)
    u=unit(rand(d))
    W=rand(d,d)
    W=unit(W-np.eye(d)*np.trace(W)/d)
    t=lambda z:1-4*z/3
    s=t(q)/t(p)
    def values(q,W):
        rho=phi(np.outer(u,u.conj()),t(q))
        Z=phi(W,t(q))
        def cost(M):
            return np.trace(rho@(M.conj().T@M+M@M.conj().T)).real
        a=np.linalg.norm(Z@u)**2
        b=np.linalg.norm(Z.conj().T@u)**2
        return cost(W)-2*a,cost(W)-a-b,cost
    f,D,cost=values(q,W)
    y=phi(W,s)
    g,Dp,cp=values(p,y)
    assert abs(g-f+D-Dp)<1e-12
    assert Dp>=float(retention(F(p),F(q),n))*D-1e-13
    L=V=0.
    for a in range(n):
        def drop(x):
            r=1<<a;h=d//(2*r)
            return np.trace(x.reshape(r,2,h,r,2,h),axis1=1,axis2=4).reshape(r*h,r*h)
        def lift(x):
            r=1<<a;h=d//(2*r)
            return np.einsum('ijkl,ab->iajkbl',x.reshape(r,h,r,h),np.eye(2)).reshape(d,d)
        rho=phi(np.outer(u,u.conj()),t(q))
        lam,U=np.linalg.eigh(drop(rho))
        rhs=drop(rho@W+W@rho)
        B=U@((U.conj().T@rhs@U)/(lam[:,None]+lam[None,:]))@U.conj().T
        V+=cost(W-lift(B))
        L+=cost(W-lift(drop(W)/2))
    assert D-1e-12<=V<=L+1e-12 and L<=n*float(K(F(q)))*D+1e-12
    if n==5:assert L>=.056*cost(W)-1e-12
    if n>4:return
    ops=[np.eye(2),np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
    z=[]
    for word in product(ops,repeat=n):
        U=1
        for A in word:U=np.kron(U,A)
        X=U@W@U
        z.append(np.r_[X@u,X.conj().T@u])
    z=np.array(z)
    P=np.array([1-q,q/3,q/3,q/3])
    B=np.array([[1]*4,[0,1,-1,0],[0,1,1,-2],[-q,1-q,1-q,1-q]])
    B=B*P/np.sqrt((B**2@P)[:,None])
    Q=1
    for _ in range(n):Q=np.kron(Q,B)
    energies=(abs(Q@z)**2).sum(axis=1)
    m=s*s*p/q
    factors=np.array([1,m,m,m*(1-p)/(1-q)])
    seq=np.array(list(product(range(4),repeat=n)))
    rates=factors[seq].prod(axis=1)
    assert abs(energies[1:].sum()-D)<1e-12
    assert abs(energies[1:]@rates[1:]-Dp)<1e-12
    assert abs(g-f+energies@(1-rates))<1e-12
if __name__=='__main__':
    if not __debug__:raise SystemExit('assertions required')
    import json
    q=float(F(json.loads((Path(__file__).parent/'upper/certificate.json').read_text())['q']))
    rng=np.random.default_rng(21638)
    for n in range(1,7):
        for p in (q-24e-9,.22139222157712458,.198,.152):
            test(rng,n,p,q)
    print('24 complex samples, conditional losses and variance comparison PASS')
    print('16 direct Pauli decompositions PASS')
