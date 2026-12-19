"""Numerical cross-check of the new stationarity identity on complex data.
Use arbitrary W first, and then an eigenvector on traceless matrices.
Form the physical channel and local spin kernel by different routes.
"""
from schur import np,phi,unit
import itertools as it
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).parent/'upper'))
from core import localK,rawB,F,J
if not __debug__:raise RuntimeError('Assertions required')
def test(n):
    q=F(55377,250000)
    t=float(1-4*q/3)
    d=2**n
    rng=np.random.default_rng(116*n)
    u=unit(rng.normal(size=d)+1j*rng.normal(size=d))
    T=lambda x:phi(x,t)
    rho=T(np.outer(u,u.conj()))
    def H(W):return rho@W+W@rho-2*T(np.outer(T(W)@u,u.conj()))
    M,z=localK(q)
    K=(np.asarray(M,float)/z@rawB.reshape(42,-1)).reshape(3,32,32)
    R=np.array([[1]])
    for _ in range(n):R=np.kron(R,J)
    perm=tuple(j*n+i for i in range(n) for j in range(5))
    def embed(W):
        w=(W@R.T).ravel()
        return np.kron(w,np.kron(u,np.kron(u,u))).reshape((2,)*(5*n)).transpose(perm).copy()
    def act(V):
        X=np.zeros(V.shape,complex)
        for k,c in zip(K,[1,1,-2]):
            Y=V.reshape((32,)*n)
            for i in range(n):Y=np.moveaxis(np.tensordot(k,Y,axes=(1,i)),0,i)
            X+=c*Y.reshape(X.shape)
        return X
    I=np.eye(2)
    ops=[I,I[::-1],1j*J,np.diag([1,-1])]
    from functools import reduce
    words=[np.array([reduce(np.kron,p) for p in it.product(ops,repeat=n) if sum(A is not I for A in p)==j]).reshape(-1,d*d)/np.sqrt(d) for j in range(1,n+1)]
    B=np.vstack(words)
    assert np.allclose(B@B.conj().T,np.eye(d*d-1))
    L=np.stack([H(x.reshape(d,d)).ravel() for x in B],axis=1)
    assert np.allclose(B.conj()@L,(B.conj()@L).conj().T)
    mu,x=np.linalg.eigh(B.conj()@L)
    worst=0.;num=0
    for i,coef in enumerate([unit(rng.normal(size=len(B))+1j*rng.normal(size=len(B))),x[:,0]]):
        W=(coef@B).reshape(d,d)
        v=embed(W);Kv=act(v);unitH=embed(H(W))
        assert abs(np.vdot(Kv,v)-np.vdot(H(W),W))<1e-12
        if i:assert np.linalg.norm(unitH-mu[0]*v)<1e-12
        for basis in words:
            p=embed(((basis.conj()@W.ravel())@basis).reshape(d,d))
            for a,b in [(0,3),(1,3),(3,4)]:
                for s in range(1,1+(min(2,n) if a==3 else n)):
                    for bits in it.combinations(range(n),s):
                        y=p
                        for j in bits:y=y.swapaxes(5*j+a,5*j+b)
                        left=np.vdot(Kv,y)
                        worst=max(worst,abs(left-np.vdot(unitH,y)))
                        if i:worst=max(worst,abs(left-mu[0]*np.vdot(v,y)))
                        num+=1
    assert worst<1.e-12
    print('Stationarity cross-check',n,'sites',num,'terms, max error',worst)
if __name__=='__main__':
    test(2)
    test(3)
