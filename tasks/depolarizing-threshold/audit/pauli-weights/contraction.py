"""Numerical cross-check of a Schur contraction against the original channel and its optimized transition."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent/'six'))
from pair import a, unit, phi, exact, np, T, itertools
from scipy.linalg import solve_triangular, svdvals
if not __debug__:raise RuntimeError('Assertions required')
def build():
    p=np.array([np.eye(2),np.array([[0,1],[1,0]]),np.array([[0,1j],[-1j,0]]),np.diag([1,-1])])
    L=np.array(list(itertools.product(range(4),repeat=5)))[1:]
    order=np.argsort(np.count_nonzero(L,axis=1))
    L=L[order]
    A=np.kron(p,np.kron(p,np.kron(p,np.kron(p,p))))[1:][order]
    w=np.count_nonzero(L,axis=1)
    assert np.array_equal(np.bincount(w),[0,15,90,270,405,243])
    anti=np.zeros((1023,1023),int)
    d=anti.copy()
    for i in L.T:
        b=i[:,None];c=i[None,:]
        anti+=(b!=c)&(b!=0)&(c!=0)
        d+=(b!=c)
    return A,anti,d,w
def ad(X):return X.conj().T
def measure(u,t,basis,rng):
    A,anti,d,w=basis
    v=A@u
    H=((1-anti%2)*t**d-t**(w[:,None]+w[None,:]))*(v.conj()@v.T)/16
    x=unit(rng.normal(size=1023)+1j*rng.normal(size=1023))
    W=(x@A.reshape(1023,-1)).reshape(32,32)/np.sqrt(32)
    rho=phi(np.outer(u,u.conj()),t)
    val=np.trace(rho@(W@ad(W)+ad(W)@W))-2*np.linalg.norm(phi(W,t)@u)**2
    assert abs(val-np.vdot(x,H@x))<1e-12
    S=H[15:,15:]-H[15:,:15]@np.linalg.solve(H[:15,:15],H[:15,15:])
    L=np.linalg.cholesky(S[:90,:90])
    R=np.linalg.cholesky(S[90:,90:])
    Z=solve_triangular(L,S[:90,90:],lower=True)
    D=solve_triangular(R,ad(Z),lower=True)
    r=svdvals(D)[0]
    gap=exact(u,t)[0]
    assert (abs(gap)<1.e-11 and abs(r-1)<1.e-9) or (1-r)*gap>0
    return gap,r
def main():
    rng=np.random.default_rng(202612233)
    basis=build()
    for k in (0.,.3,1.):
        p=unit(np.array([1.,0.,0.,k]))
        for delta in [1.e-5,0.,-1.e-5]:
            gap,r=measure(np.kron(a,p),T+delta,basis,rng)
            print('spectator',k,'delta t',delta,'transition gap',gap,'norm',r,flush=True)
            assert (delta==0 and abs(1-r)<1e-9) or (delta!=0 and (r-1)*delta>0)
    for i in range(4):
        u=unit(rng.normal(size=32)+1j*rng.normal(size=32))
        print('complex case',i,measure(u,T,basis,rng),flush=True)
    print('PASS 13 Schur contractions and channel evaluations')
if __name__=='__main__':main()
