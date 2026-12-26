"""Numerical audit, distinct from the rigorous inequality in verify.py.
Compare the paired spectral formula with the full physical channel.
"""
from tangent import *
from pair import exact
if not __debug__:raise RuntimeError('Assertions required')
def random(r,shape):
    return r.normal(size=shape)+1j*r.normal(size=shape)
def adj(M):return M.conj().T
def outer(u,v):return np.outer(u,v.conj())
def check(b,r,gap=None):
    n=len(b)
    Q=la.null_space(b.conj()[None,:])
    # x is transverse, y is unrestricted on the first factor
    coefs=random(r,(15,n-1))@Q.T
    x=(X.T@coefs).ravel()
    y=(Y.T@coefs).ravel()
    u0=np.kron(a,b);v0=np.kron(v,b);W0=np.kron(L,np.eye(n))
    # coefficient of the scalar quadratic after minimizing over delta W
    rho0=phi(outer(u0,u0))
    coeff=phi(outer(x,u0)+outer(u0,x))
    r1=phi(outer(y,u0)+outer(v0,x))-coeff@W0-W0@coeff
    d,V=np.linalg.eigh(rho0)
    opt=V@((adj(V)@r1@V)/(d[:,None]+d))@adj(V)
    def score(t):
        uu=u0+t*x; vv=v0+t*y; M=W0+t*opt
        S=phi(outer(uu,uu))
        return .5*np.vdot(vv,vv).real+np.vdot(M,S@M+M@S).real-2*np.vdot(phi(outer(vv,uu)),M).real
    def sec(t):return (score(t)+score(-t)-2*score(0))/(2*t*t)
    direct=(4*sec(.125)-sec(.25))/3
    d,Z=np.linalg.eigh(phi(outer(b,b)))
    C=adj(Z)@phi(coefs[:,:,None]*b.conj())@Z
    val=np.vdot(coefs,B@coefs).real
    for i in range(n):
        for j in range(n):
            t=(d[i]-d[j])/(d[i]+d[j])
            p=np.r_[C[:,i,j],C[:,j,i].conj()]
            val-=np.sum(abs(M@p)**2/(S+t*T))/(d[i]+d[j])
    assert abs(direct-val)<3e-10
    if gap is None:
        assert n in (2,4,8,16)
        gap=.0017 if n<=8 else .00055
    yp=(np.eye(8)-np.outer(a,a))@y.reshape(8,n)
    assert direct>=gap*(np.vdot(x,x)+np.vdot(yp,yp)).real-1e-10
    if n<=4: assert direct>=.0048*np.vdot(x,x).real-1e-10
    return abs(direct-val)
def replay():
    from pathlib import Path
    raw=np.load(Path(__file__).with_name('outside.npz')); rows=raw['rows']
    assert len(rows)==len(raw['u'])==128
    from outside import cuts
    for u,row in zip(raw['u'],rows,strict=True):
        assert abs(np.linalg.norm(u)-1)<1e-12
        margin=exact(u)[0]
        assert abs(margin-row[2])<2e-11
        assert abs(cuts(u)[0].min()-row[3])<2e-11
    print('Re-evaluated 128 states. Minimum 1/2-R at tail >= .02:',rows[rows[:,3]>=.02,2].min())
if __name__=='__main__':
    r=np.random.default_rng(20261222)
    cases=[unit(random(r,n)) for n in (2,4,8,16) for j in range(6)]
    cases+=[a,np.eye(8)[0],unit(np.eye(8)[0]+1j*np.eye(8)[7]),np.kron(a,np.array([0,1]))]
    print('direct vs spectral',len(cases),'max error',max(check(b,r) for b in cases))
    replay()
