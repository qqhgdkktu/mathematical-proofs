"""Six-site search, allowing pure spectator qubits and pairs at all stages.
Penalize only a nearly pure triple with the correct local marginal spectra.
All sampled vectors are independently re-evaluated. No proof of optimality.
"""
from pair import *
from concurrent.futures import ProcessPoolExecutor
if not __debug__: raise RuntimeError('Assertions required')
base=Path(__file__).resolve().parent
inds=np.stack(perms[:10]); sites1=np.stack(perms[-6:])
trips=list(itertools.combinations(range(6),3))
inc=np.array([[i in T0 for i in range(6)] for T0 in trips],float)
both=np.array([parts.index(t if 0 in t else tuple(sorted(set(sites)-set(t)))) for t in trips])
p=(1.+abs(.09639629766787056)**2)/(3.+abs(.09639629766787056)**2)
target=2*p*(1-p)
def entd(u,A):
    l=u[A]; rho=l@l.conj().transpose(0,2,1)
    g=np.empty((len(A),64),complex)
    g[np.arange(len(A))[:,None,None],A]=-4*(rho@l)
    return 1-np.sum(abs(rho)**2,axis=(1,2)),g

def motion(u):
    h,g=entd(u,inds); l,b=entd(u,sites1)
    return h[both]+3*inc@((l-target)**2),g[both]+6*(inc*(l-target))@b

def score(x,floor,eps):
    val,d=objective(x)
    if eps==0:return val,d
    (u,v),nm=unpack(x)
    m,D=motion(u)
    e=m+eps
    weights=e**(-5)
    w=(weights.mean())**.2
    r=np.maximum(0,floor-m)
    dv=(-val*w*(weights/e)/weights.sum()-.8*r)@D
    d*=w
    d.view(complex)[:64]+=(dv-u*np.vdot(u,dv).real)/nm[0,0]
    return val*w+.4*r@r,d

def first(r,i):
    ray=lambda n:unit(r.normal(size=n)+1j*r.normal(size=n))
    if i<36:
        # Momentum sectors of the cyclic shift. Two different initial rays.
        u,v=ray(64),ray(64)
        return u,v,(i//6,i%6)
    if i<48:
        # two unequal five-body branches
        u=unit(np.kron([1,0],ray(32))+(.01+.05*(i%6))*np.kron([0,1],ray(32)))
    elif i<60:
        # three weakly coupled pairs with random controlled phases
        u=np.kron(np.kron(ray(4),ray(4)),ray(4))
        X=(np.arange(64)[:,None]>>np.arange(6))&1
        H=np.triu(r.normal(size=(6,6)),1)
        u=unit(u*np.exp(1j*((X@H)*X).sum(1))+.02*ray(64))
    elif i<72:
        # nontrivial superpositions in the one- and three-excitation layers
        v=ray(64); w=np.array([k.bit_count() for k in range(64)])
        u=unit(v*((w==1)+(.02+.025*(i-60))*(w==3)+.005*(w==5)))
    elif i<84:
        u=unit(sum(np.kron(a,ray(8)).reshape((2,)*6).transpose(*r.permutation(6)).ravel()*z for z in ray(7)))
    else:
        u=ray(64)
    return u,exact(u)[1],None

def project(x,ks):
    y=x.view(complex).reshape(2,64)
    c=np.empty_like(y)
    for j,k in enumerate(ks):
        A=y[j].reshape((2,)*6)
        c[j]=sum(np.exp(-2j*np.pi*k*n/6)*A.transpose(*np.roll(np.arange(6),n)) for n in range(6)).ravel()/6.
    return c.ravel().view(float)
def objective_cyclic(x,ks):
    val,d=score(project(x,ks),.1,.07)
    return val,project(d,ks)
def stats(u):
    val,v,e=exact(u)
    ds=np.array([1-np.linalg.svd(u[p0],compute_uv=False)[0]**2 for p0 in perms])
    return np.array([val,motion(u)[0].min(),min(ds[:10]),min(ds[10:25]),min(ds[25:]),.5-e[-2]]),v
def one(i):
    rng=np.random.default_rng(62312260+i)
    u,v,ks=first(rng,i)
    x=np.stack((u,v)).ravel().view(float)
    rows=[]; states=[]
    for j,(f,eps,nit) in enumerate([(.1,.07,170),(.025,.002,190),(0.,0.,180)]):
        cyc=ks is not None and j==0
        fun=(lambda y:objective_cyclic(y,ks)) if cyc else (lambda y:score(y,f,eps))
        if i%12==0:
            s=unit(rng.normal(size=len(x))); h=1e-6
            assert abs(fun(x)[1]@s-(fun(x+h*s)[0]-fun(x-h*s)[0])/(2*h))<2e-7
        opt=minimize(fun,x,jac=True,method='L-BFGS-B',options=dict(maxiter=nit,maxcor=18,gtol=1.e-10,ftol=1.e-14))
        (u,_),_=unpack(project(opt.x,ks) if cyc else opt.x)
        row,v=stats(u)
        x=np.stack((u,v)).ravel().view(float)
        assert abs(row[0]-objective(x)[0])<1e-10
        rows.append(row); states.append(u.copy())
        if row[0]<-1e-10:
            np.savez('candidate-%d-%d.npz'%(i,j),u=u)
            raise ArithmeticError('Check sign!')
        if j==0 and cyc:
            x=x+.0004*unit(rng.normal(size=len(x)))
    return np.array(rows),np.array(states)
def check(U,A):
    assert A.shape==(96,3,6) and U.shape==(96,3,64)
    err=0.
    for u,r in zip(U.reshape(-1,64),A.reshape(-1,6),strict=True):
        assert abs(np.linalg.norm(u)-1)<1e-12
        z,v=stats(u)
        err=max(err,max(abs(z-r)),abs(r[0]-objective(np.stack((u,v)).ravel().view(float))[0]))
    assert err<1e-10
    print('PASS 288 endpoints, max error',err)
    for j in range(3):
        a0=A[:,j,:]
        for k in [0,.001,.02,.1]:
            sel=(a0[:,1]>=k)
            if sel.any():print('stage',j,'proxy >=',k,sel.sum(),'lowest gap',min(a0[sel,0]))
        print('stage',j,'min gap',min(a0[:,0]),'under 1e-10',sum(a0[:,0]<1.e-10))
    flat=A.reshape(-1,6)
    for k in [.01,.02,.05]:
        sel=np.min(flat[:,2:5],axis=1)>=k
        if sel.any():print('all cuts tail >=',k,sel.sum(),'lowest gap',min(flat[sel,0]))
    print('gap quantiles',np.quantile(flat[:,0],[0,.05,.1,.2,.3,.5,1.]))
if __name__=='__main__':
    if sys.argv[1:]==['--check']:
        z=np.load(base/'rays.npz',allow_pickle=False)
        check(z['u'],z['rows'])
    else:
        assert sys.argv[1:] in ([],['--save'])
        assert min(motion(np.kron(a,a))[0])<1.e-13
        assert np.allclose(np.sort(both),np.repeat(np.arange(10),2))
        A=[];U=[]
        with ProcessPoolExecutor(max_workers=int(os.environ.get("C11_WORKERS",1))) as pool:
            for i,(r,u) in enumerate(pool.map(one,range(96))):
                print(i,r[:,0],r[:,1],flush=True)
                A.append(r); U.append(u)
        A=np.array(A); U=np.array(U)
        if sys.argv[1:]: np.savez(base/'rays.npz',u=U,rows=A)
        check(U,A)
