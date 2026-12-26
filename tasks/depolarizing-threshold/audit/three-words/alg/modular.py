"""Smooth complexified kernel with nonzero slopes, certified by a simple modular root."""
from pathlib import Path
from hashlib import sha256
import sys
import numpy as np
from flint import fmpz, nmod_mat as Mat, nmod_poly as Poly
if not __debug__: raise RuntimeError("Enable assertions")
def validate(path):
    data=Path(path).read_bytes()
    assert sha256(data).hexdigest()=="574ba8c307b1d80399ee8697dc769c1bd05a57874ab4878d83b9ed31641d6cfc"
    c=list(map(int,data.split()))
    # H irreducible of odd degree; norm of a root is negative, so H(t^2) irreducible.
    F=Poly(c,47); z=Poly([0,1],47)
    assert F.degree()==len(c)-1==87 and c[0]*c[-1]>0
    assert z.pow_mod(47**87,F)==z
    for d in (3,29): assert (z.pow_mod(47**d,F)-z).gcd(F).degree()==0
    return c
def phi(X,p,t):
    """Single-site channel by explicit 2 x 2 blocks, acting on last two axes."""
    h=(1-t)*pow(2,-1,p)%p;k=(1-h)%p
    X=X.copy()%p
    N=X.shape[-1]
    for i in range(N.bit_length()-1):
        m=1<<i
        V=X.reshape(-1,N//(2*m),2,m,N//(2*m),2,m)
        A=V[:,:,0,:,:,0,:].copy()
        B=V[:,:,1,:,:,1,:].copy()
        V[:,:,0,:,:,0,:]=(k*A+h*B)%p
        V[:,:,1,:,:,1,:]=(k*B+h*A)%p
        V[:,:,0,:,:,1,:]*=t
        V[:,:,1,:,:,0,:]*=t
        X%=p
    return X
def check(c,n,p,t,r,v,x,y):
    N=2**n
    assert fmpz(p).is_prime() and c[-1]%p!=0 and 32*N**3*p**4<2**63
    F=Poly(c,p)
    assert F(t*t)==0 and 2*t*F.derivative()(t*t)!=0
    u=np.zeros(N,np.int64); u[0]=1;u[N-1]=r
    W=np.diag([v[i.bit_count()] for i in range(N)])%p
    W[0,-1]=x; W[-1,0]=y
    assert W[-1,-1]==0
    Phi=lambda X:phi(X,p,t)
    rho=Phi(np.outer(u,u))
    H=(rho@W+W@rho-2*Phi(np.outer(Phi(W)@u,u)))%p
    assert not np.any(H)
    B=Phi(W.T@W+W@W.T)
    D=(B-2*Phi(W).T@Phi(W))%p
    a,b=D[0,0]%p,(r*r*D[-1,-1])%p
    ell=(r*(D@u)[-1])%p
    assert (b-a-2*ell)%p==0 and u@D@u%p==0
    mat=lambda X: Mat(*X.shape,X.ravel().tolist(),p)
    values=[u@u%p,(W.ravel()@W.ravel())%p,u@B@u%p,a,b,ell,int(mat(rho).det())]
    assert 0 not in values
    I=np.eye(N,dtype=np.int64)
    C=Phi(I[:,:,None]*u[None,None,:]).reshape(N,N*N)
    M=(np.kron(rho,I)+np.kron(I,rho)-2*C.T@C)%p
    assert not ((M@W.ravel())%p).any() and not ((M@I.ravel())%p).any()
    # A specific principal cofactor is a unit. Normalize W00 when lifting.
    assert W[0,0]!=0
    minor=int(mat(M[1:-1,1:-1]).det())
    assert minor
    derivative=2*ell*pow(r,-1,p)*minor*pow(int(W[0,0])**2,-1,p)%p
    assert derivative
    print(f"n={n} p={p} t={t} r={r} derivative={derivative} cofactor={minor} rank={N*N-2}",
          "norm_u norm_W A a b slope det_rho", list(map(int,values)))
if __name__=="__main__":
    c=validate(sys.argv[1] if len(sys.argv)>1 else Path(__file__).resolve().parent/"H.txt")
    check(c,5,19,3,3,[5,3,18,0,1,0],4,16)
    check(c,4,83,26,24,[57,7,39,28,0],22,31)
    check(c,3,103,30,7,[50,18,87,0],72,45)
    check(c,2,1009,467,188,[839,857,0],773,416)
