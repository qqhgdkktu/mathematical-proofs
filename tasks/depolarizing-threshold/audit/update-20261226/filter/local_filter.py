"""Numerical cross-check of the local filter identities, no proof by samples."""
import itertools
import numpy as np
from scipy.linalg import eigvalsh, eigh
from scipy.optimize import brentq

I=np.eye(2)
P=(I,np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1]))
n=3
d=2**n
q=.2207
ps=np.array([1-q,q/3,q/3,q/3])
T=np.zeros((d*d,d*d),dtype=complex)
for w in itertools.product(range(4),repeat=n):
    U=np.array([[1]])
    for i in w: U=np.kron(U,P[i])
    T+=np.prod(ps[list(w)])*np.kron(U,U.conj())

def phi(Z):
    return (T@Z.ravel()).reshape(d,d)

sec=np.array([int(i>=d//2)-int(j>=d//2) for i in range(d) for j in range(d)])[:-1]
idx=np.concatenate([np.flatnonzero(sec==s) for s in (0,-1,1)])
k=np.count_nonzero(sec==0)
def H(u):
    r=phi(np.outer(u,u.conj()))
    K=np.kron(np.eye(d),u)@T
    return (np.kron(r,np.eye(d))+np.kron(np.eye(d),r.T)-2*K.conj().T@K)[np.ix_(idx,idx)]
def check(v,w):
    A,C=H(v)[:k,:k],H(v)[k:,k:]
    B,D=H(w)[:k,:k],H(w)[k:,k:]
    L=H(v+w)[k:,:k]
    def pencil(t):
        R=t*L.copy()
        R[:len(R)//2]=t.conjugate()*L[:len(R)//2]
        return np.block([[A+abs(t)**2*B,R.conj().T],[R,C+abs(t)**2*D]])
    for t in (0.1,3.2,0.2+0.9j,1.3j,-0.5-2j):
        assert np.linalg.norm(H(v+t*w)-pencil(t))<1e-12
    def S(s): return A+s*B-s*L.conj().T@np.linalg.solve(C+s*D,L)
    assert eigvalsh((S(.1)+S(3.9))/2-S(2))[0]>-1e-11
    return (A,B,C,D,L,pencil,S)
rng=np.random.default_rng(1626)
for _ in range(10):
    v,w=rng.normal(size=(2,d))+1j*rng.normal(size=(2,d))
    v[4:]=0
    w[:4]=0
    check(v/np.linalg.norm(v),w/np.linalg.norm(w))
print("Complex phases and Schur convexity: 10 random pairs PASS")
v=np.zeros(d,complex);v[[1,2]]=1
w=np.zeros(d,complex);w[[4,7]]=[1,.09639629766787]
A,B,C,D,L,M,S=check(v,w)
s=brentq(lambda x: eigvalsh(S(x))[0],0,1,xtol=1e-14)
r=np.sqrt(s)
e,V=eigh(M(r))
assert abs(e[0])<1e-11 and e[1]>1e-6
X,Y=V[:k,0],V[k:,0]
def val(F,z):return np.vdot(z,F@z).real
a,b,c,dd=val(A,X),s*val(B,X),val(C,Y),s*val(D,Y)
cross=-r*np.vdot(Y,L@X)
assert abs(a+b-cross)<1e-12 and abs(c+dd-cross)<1e-12
gap=cross.real-np.sqrt(a*dd)-np.sqrt(b*c)
assert gap>1e-8
eps=1e-5
deriv=val((S(s*(1+eps))-S(s*(1-eps)))/(2*eps),X)
assert abs(deriv-(dd-a))<1e-10
Z=np.zeros(d*d,complex);Z[idx]=V[:,0];Z=Z.reshape(d,d)
G=phi(Z.conj().T@Z+Z@Z.conj().T)-2*phi(Z).conj().T@phi(Z)
u=v+r*w; g=G@u
assert abs(np.vdot(r*w,g)-(dd-a))<1e-12
for i in range(3):
    left=lambda z:np.moveaxis(z.reshape(2,2,2),i,0).reshape(2,-1)
    J=left(g)@left(u).conj().T
    assert np.linalg.norm(J-J.conj().T)<1e-12 and abs(np.trace(J))<1e-12
    print(i,"eigenvalues of local gradient:",eigvalsh(J))
print("3-qubit numerical crossing q",q,"r",r,"gap",gap,"d-a",dd-a,"derivative",deriv)
print("PASS")
