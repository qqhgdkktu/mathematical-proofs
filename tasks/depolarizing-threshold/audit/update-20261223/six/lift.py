"""Coherently combine the seven moment-matching rays, using a sixth qubit.
Restricted starts, then unrestricted release. The generated inputs are numerical.
"""
from pair import *
from concurrent.futures import ProcessPoolExecutor
if not __debug__: raise RuntimeError("Enable assertions")
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'global'))
from moments import states
U=np.array([unit(np.array([s.get(i,0) for i in range(32)],float)) for s in states])
assert np.linalg.matrix_rank(U)==7
weights=np.array([.89872980085,.01284290838,.08079646745,.00223195923,.004623291145,6.5346912e-7,.0007749194835])
perm=list(itertools.combinations(range(7),2))
def one(i):
    rng=np.random.default_rng(623121100+i)
    j,k=perm[i%21]
    full=i>=21
    M=np.kron(np.eye(2),np.linalg.qr(U.T)[0]) if full else np.stack((np.kron([1,0],U[j]),np.kron([0,1],U[k]))).T
    if full:
        R=rng.normal(size=(2,7))+1j*rng.normal(size=(2,7))
        y=(R*np.sqrt(weights))@U
        y[0]+=U[j];y[1]+=1j*U[k];u=unit(y.ravel())
    else:u=unit(M@np.ones(2)).astype(complex)
    v=exact(u)[1]
    d=M.shape[1]
    def lift(x):
        a,b=np.split(x.view(complex),[d])
        return np.concatenate([M@a,b]).view(float)
    def fun(x):
        val,gr=objective(lift(x))
        a,b=gr.view(complex).reshape(2,64)
        return val,np.concatenate([M.T@a,b]).view(float)
    z=np.concatenate((M.T@u,v)).view(float)
    p=unit(rng.normal(size=len(z)));h=1e-6
    assert abs(fun(z)[1]@p-(fun(z+h*p)[0]-fun(z-h*p)[0])/(2*h))<1e-7
    opt=dict(maxiter=240,maxcor=14,gtol=4e-11,ftol=1.e-14)
    out=minimize(fun,z,jac=True,method='L-BFGS-B',options=opt)
    (w,v1),_=unpack(lift(out.x))
    # Restart with the best eigenvector before releasing the restriction.
    y=np.stack([w,exact(w)[1]]).ravel().view(float)
    y+=.004*unit(rng.normal(size=len(y)))
    out=minimize(objective,y,jac=True,method='L-BFGS-B',options=opt)
    (x,_),_=unpack(out.x)
    mat=np.stack((u,w,x))
    vals=np.array([exact(b)[0] for b in mat])
    return vals,mat
def check(A,Z):
    assert A.shape==(42,3) and Z.shape==(42,3,64)
    for i,(r,z) in enumerate(zip(A,Z,strict=True)):
        for v,w in zip(r,z,strict=True):
            assert abs(np.linalg.norm(w)-1)<1e-12
            g,e,_=exact(w)
            assert abs(g-v)<2e-11 and abs(v-objective(np.stack([w,e]).ravel().view(float))[0])<2e-11
    print('PASS 126 endpoints. Initial, restricted, unrestricted')
    for s in [A[:21],A[21:]]:print('minima',s.min(axis=0),'counts below 1e-10',np.sum(s<1e-10,axis=0))
if __name__=='__main__':
    args=sys.argv[1:]
    if args==['--check']:
        z=np.load(base/'lifts.npz',allow_pickle=False)
        check(z['g'],z['u'])
    else:
        assert args in ([],['--save'])
        with ProcessPoolExecutor(max_workers=int(os.environ.get("C11_WORKERS",1))) as pool:
            rows=[];statesout=[]
            for i,(r,z) in enumerate(pool.map(one,range(42))):
                print(i,r,flush=True)
                rows.append(r); statesout.append(z)
        A=np.array(rows);Z=np.array(statesout)
        if args:np.savez(base/'lifts.npz',g=A,u=Z)
        check(A,Z)
