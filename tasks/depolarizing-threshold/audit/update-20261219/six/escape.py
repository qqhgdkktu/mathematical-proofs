"""Deflate all 3|3 factorizations by a smooth inverse power and release."""
from search import *
def lost(x,reg,t):
    f,g=objective(x,t=t)
    (u,v),nm=unpack(x)
    w=[];s=0.;der=np.zeros_like(u)
    for ind in perms[:10]:
        m=u[ind]; r=m@m.conj().T
        a=reg+1.-np.vdot(r,r).real
        s+=a**-4
        der[ind]+=4*a**-5*(r@m)
    fac=(s/10)**.25
    out=g*fac
    out.view(complex)[:64]+=(f*fac/s/nm[0,0])*(der-u*np.vdot(u,der).real)
    return f*fac,out
def sample(r,j):
    rand=lambda n:unit(r.normal(size=n)+1j*r.normal(size=n))
    if j%4==0:return rand(64)
    if j%4==1:
        z=np.kron(a,a); e=rand(64).reshape(8,8)
        m=np.eye(8)-np.outer(a,a.conj())
        return unit(z+r.uniform(.02,.85)*(m@e@m).ravel())
    if j%4==2:
        # rotate a superposition of three inequivalent cuts
        return unit(sum(c*np.kron(a,rand(8)).reshape([2]*6).transpose(r.permutation(6)).ravel() for c in rand(3)))
    z=rand(64);z[r.permutation(64)[int(r.integers(6,23)):]]=0
    return unit(z)
def gradcheck():
    r=np.random.default_rng(1160)
    for j in range(4):
        x=np.stack([sample(r,j),sample(r,0)]).ravel().view(float)
        f,g=lost(x,.002,T)
        p=unit(r.normal(size=x.size));h=2e-6
        e=abs(p@g-(lost(x+p*h,.002,T)[0]-lost(x-p*h,.002,T)[0])/(2*h))
        assert e<2e-7,e
        print('grad',j,e,flush=True)
def go(n,seed):
    gradcheck()
    r=np.random.default_rng(seed);U=[];R=[];tm=time.time()
    for j in range(n):
        u=sample(r,j);v=exact(u)[1]
        q0=r.choice([Q,.219,.225,.236]) if j%3!=0 else Q
        reg=r.choice([.00003,.0004,.003])
        for stage,(func,args,it) in enumerate([(lost,(reg,1-4*q0/3),85),(lost,(.00001,T),105),(objective,(),150)]):
            x=np.stack([u,v]).ravel().view(float)
            z=minimize(func,x,args=args,method='L-BFGS-B',jac=True,options=dict(ftol=5.e-15,gtol=4.e-10,maxiter=it,maxcor=18))
            (u,v),_=unpack(z.x)
            gap,v,ev=exact(u)
            h=ent(u)[0]
            direct=objective(np.stack([u,v]).ravel().view(float))[0]
            assert abs(gap-direct)<2.e-10
            R.append([j,stage,q0,reg,z.nit,gap,min(h[:10]),min(h),.5-ev[-2],direct])
            U.append(u.copy())
            if gap < -1e-10:
                np.savez('candidate%d.npz'%seed,j=j,stage=stage,u=u,v=v,gap=gap)
                raise ValueError(gap)
        if j%4==3 or j+1==n:
            A=np.array(R)
            np.savez('escape%d.npz'%seed,rows=A,u=U,seed=seed)
            print('n',j+1,'gap',A[:,5].min(),'min at triple impurity >=1e-3,.02,.1 all>=.02',*[np.min(A[A[:,k]>=s,5],initial=1.) for k,s in [(6,.001),(6,.02),(6,.1),(7,.02)]],'seconds',round(time.time()-tm,2),flush=True)
if __name__=='__main__':go(*map(int,sys.argv[1:]))
