"""Six-site continuation through Pauli channels with identical 3-body marginals."""
import os,sys,time,itertools
from pathlib import Path
here=Path(__file__).resolve().parent
base=here.parent/'sixbase'
new=here.parent/'sixnew'
sys.path.insert(0,str(base))
from pair import a, unit, unpack, phi, ent, exact, objective, Q, T, np, minimize
from scipy.linalg import hadamard
from math import comb
if not __debug__:raise RuntimeError('Assertions required')
idx=np.arange(64)
xor=np.bitwise_xor.outer(idx,idx)
wt=np.array([i.bit_count() for i in idx])
H=hadamard(64).astype(complex)/8
product=T**wt[np.bitwise_or.outer(idx,idx)]
def channel(A,d):
    B=A[...,xor,idx]
    C=((B@H)*d)@H
    return C[...,xor,idx]
def spectrum(kind):
    # At a site B=1 means non-identity error (classes 0,1),
    # or error anticommuting with Z (classes 2,3).
    p=Q if kind<2 else 2*Q/3
    supp=[0,1,2,6 if kind%2==0 else 3]
    rhs=[comb(6,j)*p**j for j in range(4)]
    w=np.linalg.solve([[comb(i,j) for i in supp] for j in range(4)],rhs)
    assert w.min()>0 and abs(w.sum()-1)<1e-14
    prob=sum((wt==k)*a/comb(6,k) for k,a in zip(supp,w,strict=True))
    for ids in itertools.combinations(range(6),3):
        for bits in itertools.product((0,1),repeat=3):
            mask=np.logical_and.reduce([idx>>i&1==j for i,j in zip(ids,bits,strict=True)])
            assert abs(sum(prob[mask])-p**sum(bits)*(1-p)**(3-sum(bits)))<2e-15
    X,Z=idx[:,None],idx[None,:]
    d=np.zeros((64,64))
    for u in idx[prob>0]:
        if kind<2: v=(-1/3)**wt[(X|Z)&u]
        else:
            v=(X&u==0)*(-1.)**wt[Z&u]*(T/(1-p))**wt[X]
        d+=prob[u]*v
    lo=wt[X|Z]<=3
    assert np.max(abs(d[lo]-product[lo]))<2e-15
    return d
delta=[spectrum(i)-product for i in range(4)]
def loss(x,d):
    (u,v),norms=unpack(x)
    rho,S=channel(np.stack([u,v])[:,:,None]*u.conj(),d)
    l,P=np.linalg.eigh(rho);Pt=P.conj().T
    assert l[0]>0
    W=P@((Pt@S@P)/(l[:,None]+l[None,:]))@Pt
    R=W.conj().T
    F,B=channel(np.stack([W@R+R@W,W]),d)
    z=np.vdot(u,v)
    score=.5-np.vdot(S,W).real+.5*abs(z)**2
    g=np.array([2*(F@u-B.conj().T@v)+v*z.conjugate(),-2*B@u+u*z])
    y=np.stack([u,v])
    g-=y*np.sum(y.conj()*g,axis=1).real[:,None]
    return score,(g/norms).ravel().view(float)
def run(i):
    rng=np.random.default_rng(126260900+i)
    def rand():return unit(rng.normal(size=64)+1j*rng.normal(size=64))
    kind=i%4; seed=(i//4)%4
    if seed==0:u=rand()
    if seed==1:u=unit(np.kron(a,a)+.4*rand())
    if seed==2:u=unit(np.load(base/'barrier.npz')['U'][(i*7+1)%48,0]+.1*rand())
    if seed==3:u=unit(np.load(new/'subspaces.npz')['U'][(i*7+3)%36,0]+.07*rand())
    gap,v,_=exact(u)
    x=np.stack([u,unit(v+.12*rand())]).ravel().view(float)
    fo,go=objective(x); f,g=loss(x,product)
    assert abs(fo-f)<2.e-13 and np.max(abs(go-g))<5e-13
    out=[];r=[kind,seed,gap];errs=[]
    for st,(coef,cycles) in enumerate(((.994,145),(.67,80),(.23,65),(0.,155))):
        d=product+coef*delta[kind]
        fun=(lambda y:loss(y,d)) if st<3 else objective
        b=x+.008*rng.normal(size=x.size)
        e=unit(rng.normal(size=x.size));h=4e-7
        errs.append(abs(fun(b)[1]@e-(fun(b+h*e)[0]-fun(b-h*e)[0])/(2*h)))
        sol=minimize(fun,x,jac=True,method='L-BFGS-B',options=dict(maxiter=cycles,maxcor=14,gtol=5.e-10,ftol=1.5e-15))
        y=unpack(sol.x)[0];x=y.ravel().view(float)
        u,v=y
        gap,vtop,evals=exact(u)
        r+=[sol.fun,gap,.5-evals[-2],min(ent(u)[0])]
        out.append(y)
        if st==2:
            x=np.stack([unit(u+.002*rand()),unit(vtop+.003*rand())]).ravel().view(float)
    assert max(errs)<3e-7
    return r+[max(errs)],out
if __name__=='__main__':
    rows=[];U=[];start=time.monotonic()
    path=Path(sys.argv[2] if len(sys.argv)>2 else 'walk.npz')
    if path.exists():raise FileExistsError(path)
    for i in range(int(sys.argv[1])):
        r,u=run(i)
        rows.append(r);U.append(u)
        print(i,*['%.9g'%j for j in r],round(time.monotonic()-start,2),flush=True)
        np.savez(path,U=U,rows=rows)
