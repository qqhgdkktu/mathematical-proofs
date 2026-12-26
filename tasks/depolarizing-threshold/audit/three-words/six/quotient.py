"""Six-site independent depolarizing search with a cut quotient and a transition-weight tilt."""
from pathlib import Path
import sys,time
here=Path(__file__).resolve().parent
base=here.parent/'sixbase'
sys.path.insert(0,str(base))
from pair import a,unit,unpack,perms,parts,ent,exact,objective,np,minimize
from scipy.linalg import hadamard
if not __debug__:raise RuntimeError('Assertions required')
idx=np.arange(64)
xor=np.bitwise_xor.outer(idx,idx)
wt=np.array([i.bit_count() for i in idx])
H=hadamard(64).astype(complex)/8
mask=wt[np.bitwise_or.outer(idx,idx)]==6
assert mask.sum()==729 and all(len(c)==3 for c in parts[:10])
def weight(u,v):
    # Orthogonal projection of |v><u| onto the 729 weight-six Pauli words.
    C=(np.outer(v,u.conj())[xor,idx]@H)*mask
    P=(C@H)[xor,idx]
    return np.vdot(C,C).real,2*np.stack([P.conj().T@v,P@u])
cuts=np.stack(perms[:10])
def balance(u):
    # Soft minimum over the ten unordered 3+3 cuts. Max-normalized for stability.
    L=u[cuts]
    R=L@L.conj().transpose(0,2,1)
    h=1.-np.sum((R.conj()*R).real,axis=(1,2))
    eps=1.e-6
    m=h.min()+eps
    z=m/(h+eps)
    b=m*np.mean(z**8)**(-.125)
    grad=np.empty((10,64),complex)
    grad[np.arange(10)[:,None,None],cuts]=-4*(R@L)
    return b,((b/(h+eps))**9/10)@grad
def tilted(x,p,beta):
    y,norms=unpack(x)
    u,v=y
    f,g=objective(x)
    b,gb=balance(u)
    e,de=weight(u,v)
    sc=b**(-p)
    r=-beta*de
    r[0]-=p*f*sc/b*gb
    r-=y*np.sum(y.conj()*r,axis=1).real[:,None]
    return f*sc-beta*e,g*sc+(r/norms).ravel().view(float)
def init(rng,kind):
    def rand(d=64):return unit(rng.normal(size=d)+1j*rng.normal(size=d))
    if kind==0:return rand()
    if kind==1:
        # coherent mixture of six complementary basis pairs
        y=np.zeros(64,complex)
        j=rng.choice(32,6,replace=False)
        y[j]=rand(6)
        y[63-j]=np.abs(y[j])*np.exp(2j*np.pi*rng.random(6))
        return unit(y+.11*rand())
    if kind==2:
        # phase frustration across two critical triples, after local basis rotations
        X=np.kron(a,a).reshape((2,)*6)
        for i in range(6):
            U=np.linalg.qr(rand(4).reshape(2,2))[0]
            X=np.moveaxis(np.tensordot(U,X,axes=(1,i)),0,i)
        return unit(X.ravel()*np.exp(1j*rng.normal(size=64)*.7)+.05*rand())
    if kind==3:
        # Uniform-amplitude random three-body phase hypergraph, followed by perturbation
        b=((idx[:,None]>>np.arange(6))&1)*2.-1
        z=rng.normal(size=(6,6,6))
        ang=np.einsum('bi,bj,bk,ijk->b',b,b,b,z)/12
        return unit(np.exp(1j*ang)/8+.09*rand())
    raise ValueError(kind)
def run(i):
    rng=np.random.default_rng(202612266101+i)
    kind=(i//6)%4
    p=(1.07,1.5)[i%2]
    beta=(-.035,.035,0.)[(i//2)%3]
    u=init(rng,kind)
    g,v,_=exact(u)
    x=np.stack((u,v)).ravel().view(float)
    assert abs(g-objective(x)[0])<2.e-12
    U=[];r=[kind,p,beta,g,weight(u,v)[0]];err=[]
    for stage,(exponent,tilt,steps) in enumerate(((p,beta,140),(p,0,180),(0,0,240))):
        fun=(lambda z:tilted(z,exponent,tilt)) if stage<2 else objective
        probe=x+.01*rng.normal(size=len(x))
        step=unit(rng.normal(size=len(x)));eps=2.e-6
        err.append(abs(fun(probe)[1]@step-(fun(probe+eps*step)[0]-fun(probe-eps*step)[0])/(2*eps)))
        sol=minimize(fun,x,jac=True,method='L-BFGS-B',options=dict(maxiter=steps,maxcor=18,gtol=4e-10,ftol=1.e-15))
        y=unpack(sol.x)[0]
        u,v=y;U.append(y)
        gap,t,e=exact(u)
        h=ent(u)[0]
        b=balance(u)[0]
        r.extend([sol.fun,gap,.5-e[-2],h[:10].min(),h.min(),b,weight(u,v)[0],gap/b,sol.nit])
        x=np.stack([u,t]).ravel().view(float)
    assert max(err)<2.e-6
    return np.array(r+[max(err)]),np.array(U)
if __name__=='__main__':
    rows=[];U=[]
    start=time.monotonic()
    path=Path(sys.argv[2])
    if path.exists():raise FileExistsError(path)
    for i in range(int(sys.argv[1])):
        r,u=run(i)
        rows.append(r);U.append(u)
        print(i,*['%.10g'%a for a in r],round(time.monotonic()-start,3),flush=True)
        if i%4==3 or i+1==int(sys.argv[1]):np.savez(path,U=U,rows=rows)
