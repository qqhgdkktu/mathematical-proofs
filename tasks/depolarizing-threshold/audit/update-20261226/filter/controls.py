"""Numerical controls with full 5-site matrices. Only relative.py certifies the scalar inequalities."""
from pathlib import Path
import sys
import itertools
from functools import reduce
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from relative import p,q,eps,coeff,den
if not __debug__: raise RuntimeError('Assertions required')
rng=np.random.default_rng(9456)
def rand(sh):
    x=rng.normal(size=sh)+1j*rng.normal(size=sh)
    return x/np.linalg.norm(x)
a=np.array([np.eye(2),[[0,1],[1,0]],[[0,-1j],[1j,0]],np.diag([1,-1])])
words=list(itertools.product(range(4),repeat=5))
weights=np.count_nonzero(words,axis=1)
P=np.stack([reduce(np.kron,a[list(w)]) for w in words])
def prob(t):
    return (1-t)**(5-weights)*(t/3)**weights
def V(z):
    return np.einsum('k,kij->ij',z,P)
def mean(W,t):
    return V((1-4*t/3)**weights*npc(W))
def npc(W):
    return (P.conj().reshape(1024,-1)@W.ravel())/32
def T(x):
    # Apply the Fourier multiplier directly on the 4-ary index.
    x=x.reshape((4,)*5+(-1,))
    M=np.ones((4,4))/4
    terms=[x]
    for j in range(5):
        old=terms;terms=[np.zeros_like(x) for _ in range(len(old)+1)]
        for k,r in enumerate(old):
            y=np.moveaxis(np.tensordot(M,r,axes=(1,j)),0,j)
            terms[k]+=y
            terms[k+1]+=r-y
    return sum(c*y for c,y in zip(coeff,terms,strict=True)).reshape(1024,-1)/den
def check(W,u,t):
    Y=mean(W,t)
    B=mean(W.conj().T@W+W@W.conj().T,t)
    D=B-2*Y.conj().T@Y
    R=mean(np.outer(u,u.conj()),t)
    K=R@W+W@R-2*mean(np.outer(Y@u,u.conj()),t)
    assert abs(np.vdot(u,D@u)-np.vdot(W,K))<1e-13
    gauges=np.stack([P[4**k]@u for k in range(5)],axis=1)
    g=D@u
    # General residual version of the simultaneous slope bound (not assuming f=0).
    f=np.vdot(u,g).real
    A=np.vdot(u,B@u).real
    Z=gauges-np.outer(u,(u.conj()@B@gauges)/A)
    C=Z.conj().T@B@Z
    b=Z.conj().T@g
    e=float(eps)
    assert np.linalg.eigvalsh(((1-e)*f+e*A-f*f/A)*C-np.outer(b,b.conj()))[0]>-1e-13
    return f,A
for _ in range(3):
    W=rand((32,32))
    u=rand(32)
    Y=V(npc(W)*(np.array(coeff)[weights]/den))
    def field(Z):
        return np.einsum('kij,kj->ki',P,(P@u)@Z.T)
    for Z,U in [(W,Y),(W.conj().T,Y.conj().T)]:
        F=field(Z)
        assert np.max(abs(T(F)-field(U)))<1e-13
        assert np.max(abs(prob(float(p))@F-mean(Z,float(p))@u))<1e-13
    f,A=check(W,u,float(p))
    h,B=check(Y,u,float(q))
    assert f+float(eps)*A>h>0
print('PASS independent 5-site Pauli characters, both operator orders and joint slope bound (numerical)')
