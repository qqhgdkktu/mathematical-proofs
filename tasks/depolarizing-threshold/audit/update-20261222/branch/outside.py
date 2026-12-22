"""Numerical search on all ten balanced cuts, measured in Schmidt mass."""
from pair import *
if not __debug__: raise RuntimeError("Enable assertions")
def cuts(u):
    m=np.stack([u[i] for i in perms[:10]])
    l,s,r=np.linalg.svd(m)
    gr=np.zeros((10,64),complex)
    for k,i in enumerate(perms[:10]):
        gr[k,i]=-2*s[k,0]*np.outer(l[k,:,0],r[k,0,:])
    return 1-s[:,0]**2,gr
def penalty(x,floor,k):
    val,d=objective(x)
    if k==0:return val,d
    (u,v),nm=unpack(x)
    tau,g=cuts(u)
    r=np.maximum(0,floor-tau)
    p=-2*k*(r@g)
    d.view(complex)[:64]+=(p-u*np.vdot(u,p).real)/nm[0,0]
    return val+k*r@r,d
def samples(r):
    ray=lambda n:unit(r.normal(size=n)+1j*r.normal(size=n))
    E=np.eye(8)
    sym=np.stack([E[0],unit(E[1]+E[2]+E[4]),unit(E[3]+E[5]+E[6]),E[7]])
    for i in range(8):
        yield 'random',ray(64)
        # Interleaved cuts with two logical qubit branches, weights vary independently.
        w=ray(8)
        f=unit(w+.7*ray(8))
        yield 'branches',unit((np.outer(w,E[0])+np.outer(f,E[7])).ravel()+.05*ray(64))
        yield 'dicke',unit(ray(16)@np.kron(sym,sym)+.08*ray(64))
        # Isometric factors plus random couplings on matching pairs
        m=unit(np.kron(a,ray(8))+.28*np.kron(ray(8),a))
        for j in range(3):
            ang=r.uniform(.2,1.3)
            m=m*np.cos(ang)+1j*np.sin(ang)*m.reshape((2,)*6).swapaxes(j,j+3).ravel()
        yield 'exchanges',unit(m+.015*ray(64))
def main():
    r=np.random.default_rng(221226);start=time.time()
    U=[];rows=[]
    for j,(tag,u) in enumerate(samples(r)):
        x=np.stack((u,exact(u)[1])).ravel().view(float)
        if j==0:
            s=unit(r.normal(size=x.size));h=2e-6
            f=lambda x:penalty(x,.55,.3)
            err=abs(s@f(x)[1]-(f(x+h*s)[0]-f(x-h*s)[0])/(2*h))
            print('gradient err',err); assert err<2e-7
        for stage,(floor,k,lim) in enumerate([(.24,.4,100),(.09,3,95),(.025,6,90),(0.,0.,130)]):
            z=minimize(penalty,x,args=(floor,k),method='L-BFGS-B',jac=True,options=dict(ftol=5e-15,gtol=4e-10,maxiter=lim,maxcor=18))
            (u,v),_=unpack(z.x)
            val,v,_=exact(u)
            x=np.stack((u,v)).ravel().view(float)
            assert abs(val-objective(x)[0])<2e-10
            tau=cuts(u)[0].min()
            U.append(u.copy());rows.append((j,stage,val,tau,z.nit,int(z.success)))
            if val< -1e-10:
                np.savez('alarm.npz',u=u);raise ArithmeticError('Verify independently')
        print(j,tag,[(round(t[2],11),round(t[3],7)) for t in rows[-4:]],round(time.time()-start,1),flush=True)
        np.savez('outside.npz',u=U,rows=rows)
    A=np.array(rows)
    for floor in [0,.001,.02,.08,.2]:
        ok=A[:,3]>=floor
        print('min tail mass',floor,'count',ok.sum(),'best gap',A[ok,2].min(initial=1.))
if __name__=='__main__':main()
