"""Finite witness for square-free restrictions of the five-site determinant."""
from pathlib import Path
from hashlib import sha256
import time,sys
import numpy as np
from flint import nmod_mat as Mat, nmod_poly as Poly, fmpz
if not __debug__:raise RuntimeError('Assertions required')
def coeffs(p,t):
    b=Path(__file__).with_name('H.txt').read_bytes()
    assert sha256(b).hexdigest()=='574ba8c307b1d80399ee8697dc769c1bd05a57874ab4878d83b9ed31641d6cfc'
    c=list(map(int,b.split()))
    from fractions import Fraction
    def at(q):
        z=(1-4*q/3)**2
        y=0
        for a in c[::-1]:y=y*z+a
        return y
    q=Fraction('0.22139222157712458061741315580171')
    assert at(q)*at(q+Fraction(1,10**32))<0
    h=Poly(c,47);z=Poly([0,1],47);a=z
    assert h.degree()==87 and c[0]*c[-1]>0
    for j in range(1,88):
        a=a.pow_mod(47,h)
        if j in (3,29):assert h.gcd(a-z).degree()==0
    assert a==z and fmpz(p).is_prime() and p>2 and c[-1]%p!=0
    assert Poly(c,p)(t*t)==0
    print('PASS H and prime',p,'t',t,flush=True)
def channel(M,p,t):
    h=((1-t)*pow(2,-1,p))%p
    d=M.shape[-1]
    M=np.ascontiguousarray(M%p)
    for i in range(d.bit_length()-1):
        m=1<<i
        n=d//(2*m)
        X=M.reshape(-1,n,2,m,n,2,m)
        Tr=(X[:,:,0,:,:,0,:]+X[:,:,1,:,:,1,:])*h
        M*=t
        X[:,:,0,:,:,0,:]+=Tr
        X[:,:,1,:,:,1,:]+=Tr
        M%=p
    return M
def mat(A,p):
    return Mat(*A.shape,A.ravel().tolist(),p)
def form(u,p,t):
    n=len(u)
    I=np.eye(n,dtype=np.int64)
    C=channel(I[:,:,None]*u[None,None,:],p,t).reshape(n,n*n)
    rho=channel(np.outer(u,u),p,t)
    A=(np.kron(rho,I)+np.kron(I,rho.T)-2*C.T@C)%p
    assert np.array_equal(A,A.T) and not ((A@I.ravel())%p).any()
    return mat(A[:-1,:-1],p)
def vect(n,p,seed):
    return np.array([int.from_bytes(sha256(('%d/%d'%(seed,i)).encode('ascii')).digest()[:4],'big')%p for i in range(n)],np.int64)
def run(bits=5,p=103,t=30,seed=1):
    start=time.monotonic()
    coeffs(p,t)
    n=2**bits;d=n*n-1
    u=vect(n,p,seed);v=vect(n,p,seed+1)
    print(u,v,flush=True)
    A=form(u,p,t);B=form(v,p,t);D=form(u+v,p,t)-A-B
    print('det endpoints',A.det(),B.det(),round(time.monotonic()-start,2),flush=True)
    assert B.det()!=0
    T=-B.inv()
    C=np.empty((2*d,2*d),dtype=np.int64)
    C[:d,:d]=0;C[:d,d:]=np.eye(d,dtype=np.int64)
    C[d:,:d]=(T*A).tolist()
    C[d:,d:]=(T*D).tolist()
    print('pencil',C.shape,round(time.monotonic()-start,2),flush=True)
    h=mat(C,p).charpoly()
    f=h.gcd(h.derivative())
    print('degree',h.degree(),'gcd',f.degree(),'seconds',time.monotonic()-start,flush=True)
    print('digest',sha256(bytes(map(int,h.coeffs()))).hexdigest(),flush=True)
    if f.degree()>0:print('factors',[(k.degree(),m) for k,m in f.factor()[1]][:25])
    for s in [0,1,7]:
        assert B.det()*h(s)==form(u+s*v,p,t).det()
    assert f.degree()==0 and h.degree()==2*d
    print('PASS simple zeros')
if __name__=='__main__':run(*map(int,sys.argv[1:]))
