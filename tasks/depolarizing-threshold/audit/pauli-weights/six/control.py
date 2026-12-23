"""Enumerate all noise strings as an independent check on the centered objective."""
from tilt import centered,tilted,objective,unit,a,exact,np,phi,Q
import itertools as it
if not __debug__:raise RuntimeError('Assertions required')
rng=np.random.default_rng(20261223)
def vec(shape):return unit(rng.normal(size=shape)+1j*rng.normal(size=shape))
def direct(u,W):
    # Index a string by the six digits of its base-four word (0=I, 1=X, 2=iY, 3=Z).
    L=np.array(list(it.product(range(4),repeat=6)))
    codes=np.arange(64)
    turns=((L==1)|(L==2))@(2**np.arange(5,-1,-1))
    phases=((L==2)|(L==3))@(2**np.arange(5,-1,-1))
    perm=turns[:,None]^codes
    signs=np.array([(-1)**k.bit_count() for k in range(64)])[phases[:,None]&codes]
    V=(u*signs)[np.arange(4096)[:,None],perm]
    # signed permutation A, then A^T W A
    Z=(V@W.T)[np.arange(4096)[:,None],perm]*signs
    p=np.array([1-Q,Q/3,Q/3,Q/3])
    wt=np.prod(p[L],axis=1)
    assert np.linalg.norm(wt@Z-phi(W)@u)<1e-12
    for i in range(1,7):
        z=Z.reshape(-1,4,4**(i-1)*64)
        z-=np.einsum('abc,b->ac',z,p)[:,None,:]
        if i>=4:
            e=wt@np.sum(abs(Z)**2,axis=1)
            assert abs(e-centered(u,W,i)[0])<2e-13
            print('PASS projected variance',i,e)
if __name__=='__main__':
    direct(vec(64),vec((64,64)))
    u=np.kron(a,vec(8)); x=np.array([u,exact(u)[1]]).ravel().view(float)
    g,e,_=tilted(x,4,1,True)
    assert abs(g)<1e-12 and abs(e)<1e-13
    x=np.array([vec(64),vec(64)]).ravel().view(float)
    v,d=objective(x);z,h=tilted(x,4,0)
    assert abs(v-z)<1e-12 and np.linalg.norm(d-h)<1e-11
    for i in (4,5,6):
        w=vec(128).view(float)
        f=lambda t:tilted(x+t*w,i,40)
        r=2e-6
        assert abs(f(0)[1]@w-(f(r)[0]-f(-r)[0])/(2*r))<1e-7
    print('PASS triple, zero tilt and complex directional derivatives')
