"""A numerical search with exact local exclusions before each score evaluation."""
from screen import classify, gauss, tangent, norm, dag, mul, frame
from schur import schur, unit, phi, a, np
from collections import Counter
from pathlib import Path
if not __debug__:raise RuntimeError('Assertions required')
def gradient(u):
    score,v,_=schur(u)
    rho,S=phi(np.array([np.outer(u,u.conj()),np.outer(v,u.conj())]))
    x,V=np.linalg.eigh(rho);H=V.conj().T
    X=V@((H@S@V)/(x[None,:]+x[:,None]))@H
    F,B=phi(np.stack([X@X.conj().T+X.conj().T@X,X]))
    z=np.vdot(u,v)
    assert abs(.5-np.vdot(S,X).real+.5*abs(z)**2-score)<1e-12
    g=2*(F@u-B.conj().T@v)+v*z.conjugate()
    return float(score),g-u*np.vdot(u,g).real
def checks():
    rng=np.random.default_rng(26)
    for k in range(5):
        u,d=map(unit,rng.normal(size=(2,32))+1j*rng.normal(size=(2,32)))
        _,g=gradient(u)
        h=2.e-5
        diff=(schur(unit(u+h*d))[0]-schur(unit(u-h*d))[0])/(2*h)
        assert abs(diff-np.vdot(d,g).real)<1.e-8
        # Independent check of the integer tangent expression on a general state.
        W=unit(u[:8]);B=d.reshape(8,4)
        V=gauss(B);w=gauss(W[:,None]);q=tangent(V,w,norm(V))
        A=B@B.conj().T
        Q=[[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]]
        m=sum(np.vdot(1j*np.kron(np.kron(np.eye(1<<j),P),np.eye(4>>j))@W,A@W).real**2 for P in Q for j in range(3))
        assert abs(float(q)-m)<2.e-15
    print('Two gradient comparisons PASS')
def starts():
    rng=np.random.default_rng(611207)
    def ray(n):return unit(rng.normal(size=n)+1j*rng.normal(size=n))
    for k in range(12):
        yield 'random',ray(32)
        yield 'pair',unit(np.kron(a,ray(4))+.09*ray(32))
        yield 'overlap',unit(np.kron(a,ray(4))+.45*np.kron(ray(4),a)+.02*ray(32))
def run():
    bins=Counter()
    def probe(u):
        s=classify(u);bins[s]+=1
        if s in ('quartic','frame','refined'):return None
        val,g=gradient(u)
        if val< -1e-10: raise RuntimeError('Possible negative value, check independently')
        return val,g
    best={}
    for label,u in starts():
        p=probe(u)
        if p is None:continue
        f,g=p
        step=1.
        for j in range(110):
            if np.linalg.norm(g)<1e-10:break
            good=False
            for k in range(14):
                w=unit(u-step*g)
                v=probe(w)
                if v is not None and v[0] < f-.0001*step*np.vdot(g,g).real:
                    good=True;break
                step*=.45
            if not good:break
            u=w;f,g=v;step=min(45.,1.45*step)
        best[label]=min(best.get(label,1.),f)
    print('36 starts',dict(bins),'screened',sum(bins.values()),'scored',sum(bins[x] for x in ('exterior','tangent','retain')))
    print('best numerical Schur margins',best,flush=True)
    assert len(best)==3 and bins['exterior']>0
if __name__=='__main__':
    checks()
    run()
