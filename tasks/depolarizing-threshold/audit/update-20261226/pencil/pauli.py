"""Exact squarefreeness witness via rational series reconstruction on a Pauli pencil."""
from pathlib import Path
import numpy as np
from flint import nmod_mat,nmod_poly,fmpz
from time import perf_counter
import sys
if not __debug__: raise RuntimeError('Run without -O')
start=perf_counter()
def report(*s):
    print(round(perf_counter()-start,3),*s,flush=True)
d=32
p,t=1009,467
from hashlib import sha256
H=Path(__file__).with_name("H.txt")
coeff=list(map(int,H.read_text().split()))
assert len(coeff)==88 and fmpz(p).is_prime() and nmod_poly(coeff,p)(t*t)==0
v=np.array([int.from_bytes(sha256(("13/%d"%i).encode()).digest()[:4],"big")%p for i in range(d)],np.int64)
u=np.eye(d,dtype=np.int64)[0]
masks=np.arange(d*d,dtype=np.int64)
indices=masks[1:]
n=len(indices)
N=2*n
parity=np.array([(-1)**(i.bit_count()%2) for i in range(d)])
xs,zs=masks//d,masks%d
j=np.arange(d)
sigma=parity[zs[:,None]&j]
weights=np.array([pow(t,int(k).bit_count(),p) for k in xs|zs])
def moments(a,b):
    return ((sigma*a[xs[:,None]^j])@b)%p
R=indices[None,:]
K=indices[:,None]^R
l=parity[zs[K]&xs[R]]
r=parity[zs[R]&xs[K]]
factor=((l+r)*weights[K]-2*l*weights[indices,None]*weights[R])%p
def Mat(z):
    M=factor*z[K]%p
    assert np.array_equal(M,M.T)
    return M
A=Mat(moments(u,u))
B=Mat(moments(v,u)+moments(u,v))
C=Mat(moments(v,v))
assert (2*n+1)*(p-1)**2<2**31
report('p,t,v',p,t,v,'block size',n)
rhs=np.concatenate([-B,-C,np.eye(n,dtype=np.int64)[:,:1]],axis=1)%p
def modmat(M):return nmod_mat(*M.shape,M.ravel().tolist(),p)
X=np.array(modmat(A).solve(modmat(rhs)).tolist(),dtype=np.int32)
assert np.all((A@X-rhs)%p==0)
report('linear solve checked')
# [x^i] (A+xB+x^2C)^(-1)_{00}, denominator degree <= N, numerator degree <= N-2.
Z=np.ascontiguousarray(X[:,:2*n])
y=np.zeros(2*n,dtype=np.int32)
y[:n]=X[:,-1]
data=[]
for i in range(2*N):
    data.append(int(y[0]))
    z=Z@y%p
    y[n:]=y[:n]
    y[:n]=z
report('series complete')
S=nmod_poly(data,p)
x=nmod_poly([0,1],p)
modulus=x**(2*N)
a,b=modulus,S
f,g=nmod_poly([],p),nmod_poly([1],p)
while b.degree()>=N:
    h,a2=divmod(a,b)
    a,b=b,a2
    f,g=g,f-h*g
assert (g*S-b)%modulus==0 and b.degree()<N and g.degree()<=N
report('degrees numerator, denominator, gcd, derivative gcd',b.degree(),g.degree(),g.gcd(b).degree(),g.gcd(g.derivative()).degree())
assert g.degree()==N and g.gcd(b).degree()==g.gcd(g.derivative()).degree()==0
report('PASS squarefree')

g*=pow(int(g[0]),-1,p)
digest=sha256(','.join(str(int(v)) for v in g.coeffs()).encode()).hexdigest()
report('digest',digest)
assert digest=='2da7716f251563a22427e627be176429e4d0cd5b03e97a9dfb032fe9082b4657'
