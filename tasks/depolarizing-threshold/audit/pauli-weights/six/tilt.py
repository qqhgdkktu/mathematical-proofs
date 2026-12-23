"""Use the centered part of the random-Pauli orbit on selected sites to escape triples."""
from pair import *
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
base=Path(__file__).resolve().parent
def adj(x):return x.conj().swapaxes(-2,-1)
def one(X,j):
    X=X.copy(order='C')
    k=1<<j;b=32//k
    M=X.reshape(-1,b,2,k,b,2,k)
    tr=(M[:,:,0,:,:,0,:]+M[:,:,1,:,:,1,:])*((1-T)*.5)
    X*=T
    M[:,:,0,:,:,0,:]+=tr
    M[:,:,1,:,:,1,:]+=tr
    return X
def centered(u,W,r):
    # For B subset of {0,...,r-1} shared errors are B plus the last 6-r sites.
    rho=np.outer(u,u.conj())[None]
    for j in range(r,6):rho=one(rho,j)
    V=W[None]
    for j in range(r):
        V=np.concatenate([V,one(V,j)])
        rho=np.concatenate([one(rho,j),-rho])
    G=V@rho
    S=adj(V)@V
    for j in reversed(range(r)):
        k=1<<j
        G=G[:k]+one(G[k:],j)
        S=one(S[:k],j)-S[k:]
    for j in range(r,6):S=one(S,j)
    gu=S[0]@u
    return np.vdot(u,gu).real,2*gu,2*G[0]
def tilted(x,r,beta,details=False):
    (u,v),nm=unpack(x)
    rho,S=phi(np.array([np.outer(u,u.conj()),np.outer(v,u.conj())]))
    lamb,P=np.linalg.eigh(rho);Pt=adj(P)
    def solve(X):return P@((Pt@X@P)/(lamb[:,None]+lamb[None,:]))@Pt
    W=solve(S);z=np.vdot(u,v)
    gap=.5-np.vdot(S,W).real+.5*abs(z)**2
    E,gu,gw=centered(u,W,r)
    if details:return gap,E,W
    H=solve(gw)
    L=W@adj(H)+adj(H)@W
    F,B,C=phi(np.array([W@adj(W)+adj(W)@W+.5*beta*(L+adj(L)),W,H]))
    g=np.array([2*(F@u-adj(B)@v)+v*z.conjugate()-beta*(gu+adj(C)@v),-2*B@u+u*z-beta*C@u])
    g-=np.array([u,v])*np.sum(np.array([u,v]).conj()*g,axis=1).real[:,None]
    return gap-beta*E,(g/nm).ravel().view(float)
def run(i):
    rng=np.random.default_rng(23122800+i)
    def rand():return unit(rng.normal(size=64)+1j*rng.normal(size=64))
    r=4+i%3
    beta=[2.,10.,40.,120.,350.,1200.][(i//3)%6]*4**(r-4)
    u=rand()
    if (i//18)%2==0:u=unit(.33*u+np.kron(a,unit(rand()[:8])))
    x=np.stack((u,exact(u)[1])).ravel().view(float)
    p=unit(rng.normal(size=len(x)));h=4e-6
    fun=lambda z:tilted(z,r,beta)
    assert abs(fun(x)[1]@p-(fun(x+h*p)[0]-fun(x-h*p)[0])/(2*h))<5e-7
    opt=dict(maxiter=70,maxcor=14,gtol=4e-10,ftol=1.e-13)
    y=minimize(fun,x,jac=True,method='L-BFGS-B',options=opt)
    (w,v),_=unpack(y.x)
    val,E,_=tilted(y.x,r,beta,True)
    h0,v0,_=exact(w)
    assert h0<=val+1e-12
    z=np.stack([w,v0]).ravel().view(float)
    opt.update(maxiter=160,ftol=1.e-14)
    out=minimize(objective,z,jac=True,method='L-BFGS-B',options=opt)
    (ww,_),_=unpack(out.x)
    h1=exact(ww)[0]
    return np.array([r,beta,E,h0,h1,ent(w)[0].min(),ent(ww)[0].min()]),np.stack((w,ww))
def check(rows,U):
    for row,pair in zip(rows,U,strict=True):
        for val,u in zip(row[3:5],pair,strict=True):
            assert abs(np.linalg.norm(u)-1)<1e-12
            g,v,_=exact(u)
            assert abs(g-val)<2e-11
            assert abs(g-objective(np.stack([u,v]).ravel().view(float))[0])<2e-11
    print('PASS',len(U)*2,'values, minima',rows[:,3:5].min(axis=0))
if __name__=='__main__':
    if sys.argv[1:]==['--check']:
        a0=np.load(base/'tilted.npz')
        check(a0['rows'],a0['U'])
    else:
        n=int(sys.argv[1]);start=time.time()
        with ProcessPoolExecutor(max_workers=int(os.getenv("C11_WORKERS","2"))) as pool:
            rows=[];U=[]
            for i,(r,w) in enumerate(pool.map(run,range(n))):
                print(i,r,'sec',round(time.time()-start,1),flush=True)
                rows.append(r);U.append(w)
        check(np.array(rows),np.array(U))
        if '--save' in sys.argv:np.savez('tilted.npz',rows=rows,U=U)
