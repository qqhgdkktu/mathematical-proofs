"""Numerical checks for three triples. The proof uses tensorization, not sampling."""
from cross import check, phi, adj, outer, random, np, unit, a
if not __debug__: raise RuntimeError("Enable assertions")

def matrices(u):
    n=len(u)
    d,p=np.linalg.eigh(phi(outer(u,u)))
    c=adj(p) @ phi(np.eye(n)[:,:,None]*u.conj()) @ p
    def gram(weights):
        k=(c/np.sqrt(weights)).reshape(n,-1).T
        return adj(k)@k
    return gram(d[:,None]+d[None,:]),gram(d[None,:])

def audit(b,c,r):
    u=np.kron(b,c)
    fb,gb=matrices(b)
    fc,gc=matrices(c)
    f,g=matrices(u)
    err=np.max(abs(g-np.kron(gb,gc)))
    assert err<1e-12
    top=lambda m: np.linalg.eigvalsh(m)[-1]
    direct=top(g-outer(u,u))
    block=max(top(gb-outer(b,b)),top(gc-outer(c,c)))
    assert abs(direct-block)<1e-12 and direct<.945
    assert top(f-.5*outer(u,u))<.5-1e-9
    # Compare a quadratic variation acting on all 512 input entries with the pair formula.
    diff=check(u,r,gap=.0017)
    print('G tensor error',err,'G on complement',direct,'nine-site variation error',diff,flush=True)

if __name__=='__main__':
    r=np.random.default_rng(20261223)
    ray=lambda:unit(random(r,8))
    e=np.eye(8)
    for b,c in [(e[0],e[7]),(unit(e[0]+1j*e[7]),ray()),(ray(),ray()),
                (unit(a+.01*ray()),unit(a+.02*ray()))]:
        audit(b,c,r)
    print('PASS 4 nine-site diagnostics')
