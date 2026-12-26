"""Reusable numerical oracle, independent of the exact interval verifier."""
from schur import np, unit, phi, a, schur
from pathlib import Path
def gradient(u):
    score,v,_=schur(u)
    rho,S=phi(np.array([np.outer(u,u.conj()),np.outer(v,u.conj())]))
    x,V=np.linalg.eigh(rho);H=V.conj().T
    X=V@((H@S@V)/(x[None,:]+x[:,None]))@H
    F,B=phi(np.stack([X@X.conj().T+X.conj().T@X,X]))
    z=np.vdot(u,v)
    assert abs(.5-np.vdot(S,X).real+.5*abs(z)**2-score)<1e-12
    g=2*(F@u-B.conj().T@v)+v*z.conjugate()
    return float(score),g-u*np.vdot(u,g).real
N=6
cuts=[np.arange(64).reshape((2,)*N).transpose(tuple(j for j in range(N) if j!=i)+(i,)).reshape(32,2) for i in range(N)]

def reduced6(u,ix):
    x=u[ix]
    rho=phi(x@x.conj().T)
    C=phi(np.eye(64)[:,ix]@x.conj().T)
    l,P=np.linalg.eigh(rho)
    den=l[:,None]+l[None,:]
    Z=((P.conj().T@C@P)/np.sqrt(den)).reshape(64,-1).T
    e,V=np.linalg.eigh(Z.conj().T@Z-.5*np.outer(u,u.conj()))
    v=V[:,-1]
    W=P@((P.conj().T@phi(v[ix]@x.conj().T)@P)/den)@P.conj().T
    A,B=phi(np.stack([W.conj().T@W+W@W.conj().T,W]))
    g=np.empty_like(u);g[ix]=2*(A@x-B.conj().T@v[ix])
    return .5-e[-1],g-u*np.vdot(u,g).real

def evaluate(u):
    m,g=gradient(u)
    pairs=[reduced6(u,ix) for ix in cuts]
    return m,g,np.array([p[0]-m for p in pairs]),np.array([p[1]-g for p in pairs])
