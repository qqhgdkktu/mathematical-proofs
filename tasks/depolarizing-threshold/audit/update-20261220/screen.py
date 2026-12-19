"""Rigorous neighbourhood tests on stored binary vectors, plus a numerical probe.
All exclusions are decided using integers after normalizing the input implicitly.
Floating point only proposes frames, prioritizes tests and scores survivors.
"""
from schur import schur,unit,a
from geometry import TAU,DELTA,R0,Z1,ETA,F
from lift import direct
import numpy as np
from itertools import combinations
from pathlib import Path
from collections import Counter
if not __debug__: raise RuntimeError("Enable assertions")
triples=list(combinations(range(5),3))
def ids(T):
    return np.arange(32).reshape((2,)*5).transpose(T+tuple(k for k in range(5) if k not in T)).reshape(8,4)
orders=list(map(ids,triples))
def gauss(z):
    x=[float(t).as_integer_ratio() for v in z.flat for t in (v.real,v.imag)]
    d=max(b for n,b in x)
    return tuple(np.array([n*(d//b) for n,b in y],object).reshape(z.shape) for y in (x[::2],x[1::2]))
def dag(M):
    return M[0].T,-M[1].T
def mul(A,B,op=np.matmul):
    x,y=A;z,w=B
    return op(x,z)-op(y,w),op(x,w)+op(y,z)
def norm(A):
    return sum(int(m.ravel()@m.ravel()) for m in A)
def marginal(V,j):
    return tuple(m.reshape(2,2,2,4).swapaxes(0,j).reshape(2,16) for m in V)
def marginals(V,n):
    R=[];x=[]
    for j in range(3):
        v=marginal(V,j)
        h,k=mul(v,dag(v))
        M=(2*h-n*np.eye(2,dtype=object),2*k)
        R.append(M)
        x.append(F(norm(M),2*n*n)/R0**2)
    return R,x
def exactcut(V,n,P,R,x):
    rho=mul(V,dag(V))
    C=mul(mul(R[0],R[1],np.kron),R[2],np.kron)
    y,z=mul(rho,C)
    assert np.trace(z)==0
    E=sum(t+t*t for t in x)/6+F(int(np.trace(y)),n**4)/R0**3
    return (1-P)/2+F(3,5)*sum((t-1)**2 for t in x)+E/2
def frame(B):
    # Eigenvectors of the single-site marginals, corrected by local phases.
    U=[]
    for i in range(3):
        C=B.reshape(2,2,2,4).swapaxes(0,i).reshape(2,16)
        p,q=np.linalg.eigh(C@C.conj().T)[1][:,-1]
        U.append(np.array([[p,-q.conjugate()],[q,p.conjugate()]]))
    H=np.kron(np.kron(*U[:2]),U[2]).conj().T@B
    w=np.linalg.eigh(H@H.conj().T)[1][:,-1]
    M=np.array([[1,*map(int,format(t,'03b'))] for t in (1,2,4,7)])
    phases=np.linalg.solve(M,np.angle(w[[1,2,4,7]]))
    for j in range(3):
        U[j]=U[j]@np.diag(np.exp(.5j*phases[j+1]*np.array([-1,1])))
    def rounded():
        exact=[]
        for A in U:
            p,q=A[:,0]
            exact.append(gauss(np.array([[p,-q.conjugate()],[q,p.conjugate()]])))
        h=mul(mul(exact[0],exact[1],np.kron),exact[2],np.kron)
        t=np.array([0,1,1,0,1,0,0,0],object)*Z1.denominator
        t[7]=Z1.numerator
        return tuple((v@t).reshape(8,1) for v in h)
    yield rounded()
    P=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
    G=np.stack([1j*np.kron(np.kron(np.eye(1<<j),A),np.eye(4>>j)) for j in range(3) for A in P])
    for _ in range(9):
        w=np.kron(np.kron(*U[:2]),U[2])@a
        v=G@w
        residual=B-np.outer(w,w.conj()@B)
        jac=v[:,:,None]*(w.conj()@B)+w[None,:,None]*(v.conj()@B)[:,None,:]
        step=np.linalg.lstsq(jac.reshape(9,-1).view(float).T,residual.ravel().view(float),rcond=None)[0]
        if np.linalg.norm(step)<1.e-14:break
        for j,t in enumerate(step.reshape(3,3)):
            U[j]=(np.eye(2)+1j*np.einsum('k,kij->ij',t,P))@U[j]/np.sqrt(1+t@t)
    yield rounded()

def tangent(V,w,n):
    # Sum of squared real projections on i times the nine local Paulis.
    # <i sigma w, w> is imaginary, so the scalar part drops out.
    y=mul(V,mul(dag(V),w))
    re,im=w; R,I=y
    out=0
    for bit in (1,2,4):
        k=np.arange(8);ix=k^bit
        s=np.where(k&bit,-1,1)[:,None].astype(object)
        for A,B in [(-im[ix],re[ix]),(s*re[ix],s*im[ix]),(-s*im,s*re)]:
            out+=int((A*R+B*I).sum())**2
    return F(out,(n*norm(w))**2)

def test_frame(V,n,B):
    for k,w in enumerate(frame(B)):
        h=F(norm(mul(dag(w),V)),norm(w)*n)
        assert 0<=h<=1
        if h>(1-(DELTA-ETA)**2/2)**2:
            return 'frame' if not k else 'refined'
        if k and 1-h<=F('.007')**2:
            if h+4900*tangent(V,w,n)<(1-(DELTA+ETA)**2/2)**2:
                return 'tangent'
    return 'retain'

def classify(u):
    z=gauss(u)
    n=norm(z)
    assert n>0
    undecided=used_tangent=False
    for ix in orders:
        V=tuple(v[ix] for v in z)
        P=F(norm(mul(V,dag(V))),n**2)
        assert 0<P<=1
        if 1-P>2*DELTA**2:continue
        R,x=marginals(V,n)
        rad=2*DELTA+F(1,10**12)
        if any(not (R0-rad)**2<=t*R0**2<=(R0+rad)**2 for t in x):continue
        g=exactcut(V,n,P,R,x)
        B=unit(u[ix])
        assert abs(float(g)-direct(B@B.conj().T))<1e-10
        if g<=TAU:return 'quartic'
        status=test_frame(V,n,B)
        if status in ('frame','refined'):return status
        if status=='tangent':used_tangent=True
        else:undecided=True
    return 'retain' if undecided else ('tangent' if used_tangent else 'exterior')
def clouds(levels=None):
    rng=np.random.default_rng(74611)
    def ray(n):return unit(rng.normal(size=n)+1j*rng.normal(size=n))
    for k in range(32):
        ix=orders[k%10]
        v=np.kron(a,ray(4))
        for i in range(5):
            p,q=ray(2)
            U=np.array([[p,-q.conjugate()],[q,p.conjugate()]])
            v=(np.kron(np.kron(np.eye(1<<i),U),np.eye(16>>i))@v)
        seed=np.empty(32,complex)
        seed[ix]=v.reshape(8,4)
        w=ray(32);w=unit(w-seed*np.vdot(seed,w))
        for c in (levels or [0,.02,.2,.6,.95,1.05,1.5,4,20]):
            t=c*float(DELTA)
            yield unit(seed*(1-t*t/2)+w*t*np.sqrt(1-t*t/4))
def probe(label,data):
    bins=Counter();scores=[]
    for u in data:
        status=classify(u);bins[status]+=1
        if status in ('exterior','tangent','retain'):
            s=schur(unit(u))[0]
            scores.append(s)
            if s < -1e-10:raise RuntimeError('Check negative candidate at high precision')
    print(label,sum(bins.values()),dict(bins),'scored',len(scores),'min numerical Schur margin',min(scores) if scores else None,flush=True)
    return bins
if __name__=='__main__':
    a1=probe('archive',np.load(Path(__file__).with_name('assault.npz'))['u'])
    a2=probe('nearby',clouds())
    a3=probe('boundary',clouds([1.10,1.15,1.20,1.25,1.30,1.35]))
    assert sum(a3.values())==192 and a3['tangent']>0
    assert sum(a1.values())==360 and sum(a2.values())==288
    assert a2['quartic']>=64 and a2['frame']>0 and a2['exterior']>0
