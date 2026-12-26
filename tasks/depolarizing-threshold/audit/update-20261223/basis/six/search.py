"""Numerical only. Six uses, all 15 two-site cuts and 10 balanced cuts.
Use --all to include all six one-site cuts in a second campaign.
Pass --check to audit the saved vectors only. --save generates the archive.
"""
import sys
import numpy as np
from pathlib import Path
from pair import a, unit, exact, objective, unpack, perms, parts, minimize
if not __debug__: raise RuntimeError("Enable assertions")
assert [len(x) for x in parts[:25]]==[3]*10+[2]*15
assert {tuple(sorted(c)) for c in parts}==set(parts) and len(set(parts))==31


allcuts="--all" in sys.argv[1:]

def purities(u):
    h=[]; d=[]
    for i,j in [(0,10),(10,25)]+([(25,31)] if allcuts else []):
        t=np.stack(perms[i:j])
        L=u[t]
        R=L@L.conj().transpose(0,2,1)
        h.extend(1-np.sum(abs(R)**2,axis=(1,2)))
        g=np.empty((len(t),64),complex)
        g[np.arange(len(t))[:,None,None],t]=-4*(R@L)
        d.extend(g)
    return np.array(h),np.array(d)


def score(x,floor,ratio):
    val,d=objective(x)
    (u,v),nm=unpack(x)
    if floor==0:return val,d
    h,D=purities(u)
    a0=np.maximum(0,floor-h)
    if ratio:
        # Smooth inverse fourth-power mean. Report the unscaled gap separately.
        b=h+1.e-5
        w=(np.mean(b**-4))**.25
        grad=-val*w*(b**-5)/np.sum(b**-4)
        d*=w
        val*=w
    else:
        grad=np.zeros(len(h))
    pen=4 if ratio else 1
    val+=pen*(a0@a0)
    z=(grad-2*pen*a0)@D
    d.view(complex)[:64]+=(z-u*np.vdot(u,z).real)/nm[0,0]
    return val,d


def distances(u):
    # All three cut sizes. Independent SVD rather than a purity surrogate.
    d=np.array([1-np.linalg.svd(u[p],compute_uv=False)[0]**2 for p in perms])
    return np.array([min(d[:10]),min(d[10:25]),min(d[25:])])


def samples(r):
    ray=lambda n:unit(r.normal(size=n)+1j*r.normal(size=n))
    E=np.eye(2)
    for _ in range(8):
        yield 'random',ray(64)
        w=np.cos(.38)*np.kron(a,ray(8))+np.sin(.38)*np.kron(ray(8),a)
        y=w.reshape((2,)*6).transpose(0,3,4,1,5,2).ravel()
        yield 'overlap',unit(w+np.exp(2j*np.pi*r.random())*y+.07*ray(64))
        if allcuts:
            z=np.kron(a,a).reshape((2,)*6)
            y=sum(z.transpose(*r.permutation(6))*g for g in ray(5))
            yield 'permuted critical',unit(y.ravel()+.1*ray(64))
        else:
            yield 'one plus five',unit(np.kron(E[0],ray(32))+.04*np.kron(E[1],ray(32)))
        x=np.arange(64)[:,None]>>np.arange(6)&1
        g=r.choice([0.,1.],size=(6,6),p=[.47,.53])
        angles=np.triu(g*(np.pi+.28*r.normal(size=(6,6))),1)
        z=np.exp(1j*np.sum((x@angles)*x,axis=1))
        yield 'weighted graph', unit(z+.35*ray(64))


def generate():
    rng=np.random.default_rng(202612233+int(allcuts))
    rows=[]; states=[]
    for j,(tag,u) in enumerate(samples(rng)):
        x=np.stack((u,exact(u)[1])).ravel().view(float)
        for stage,(floor,ratio,lim) in enumerate([(.30,False,110),(.16,True,120),(.045,True,105),(.035,False,110),(0.,False,90)]):
            if j<2 and stage<4:
                p=unit(rng.normal(size=len(x))); h=1e-6
                f=lambda y:score(y,floor,ratio)
                err=abs(f(x)[1]@p-(f(x+h*p)[0]-f(x-h*p)[0])/(2*h))
                assert err<1e-7
                print('gradient',j,stage,err)
            opt=minimize(score,x,args=(floor,ratio),method='L-BFGS-B',jac=True,
                         options=dict(maxiter=lim,maxcor=16,gtol=4e-10,ftol=1.e-14))
            (u,v),_=unpack(opt.x)
            val,v,_=exact(u)
            x=np.stack((u,v)).ravel().view(float)
            assert abs(val-objective(x)[0])<2e-10
            if val< -1e-10:
                np.savez('candidate.npz',u=u)
                raise ArithmeticError('Verify the sign independently')
            rows.append((j,stage,val,*distances(u),opt.nit,int(opt.success)))
            states.append(u.copy())
        print(j,tag,[(round(e[2],10),round(min(e[3:5]),6)) for e in rows[-5:]],flush=True)
    return np.array(states),np.array(rows)


def check(U,A):
    assert A.shape==(160,8) and U.shape==(160,64)
    assert np.array_equal(A[:,0],np.arange(160)//5)
    assert np.array_equal(A[:,1],np.arange(160)%5)
    worst=0.
    for u,e in zip(U,A,strict=True):
        assert abs(np.linalg.norm(u)-1)<1e-12
        val,v,_=exact(u)
        assert abs(val-e[2])<1e-11
        worst=max(worst,abs(val-objective(np.stack([u,v]).ravel().view(float))[0]))
        assert max(abs(distances(u)-e[3:6]))<2e-12
    assert worst<2e-10
    print("160 correlated endpoints. Maximum discrepancy",worst)
    for t in (0.,.01,.02,.05,.1):
        good=np.min(A[:,3:6 if allcuts else 5],axis=1)>=t
        if good.any():print('mass >=',t,'count',sum(good),'min gap',min(A[good,2]))
    ok=np.min(A[:,3:6 if allcuts else 5],axis=1)>=.02
    print('Of these at .02 with single-site tail < .001',sum(ok&(A[:,5]<.001)))
    print("minimum all",min(A[:,2]),"negative beyond tolerance",sum(A[:,2]<-1e-10))


if __name__=='__main__':
    args=[x for x in sys.argv[1:] if x!="--all"]
    archive="all.npz" if allcuts else "states.npz"
    if args==['--check']:
        z=np.load(Path(__file__).with_name(archive),allow_pickle=False)
        check(z['u'],z['rows'])
    elif args in ([],['--save']):
        u,rows=generate()
        check(u,rows)
        if args:np.savez(archive,u=u,rows=rows)
    else:raise SystemExit('Expected no options, --check or --save')
