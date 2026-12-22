"""Numerical cross-check of all 206 columns and the expansion in computational coordinates."""
import radius as root
from search import phi,unit
import numpy as np
if not __debug__:raise SystemExit('Assertions required')
def array(k):return np.array(k.tolist(),complex)
def outer(v,w):return np.outer(v,w.conj())
def adj(X):return X.conj().T
a,L,N,R,I,P,G,E,pr,V=(array(x) for x in (root.a,root.L,root.N,root.Nreal,root.Nimag,root.P,root.G,root.E,root.R0,root.V))
a=a.ravel()
u=np.kron(a,a)
t=1-4*float(root.q)/3
r,s,k=[float(x) for x in (root.r,root.s,root.kappa)]
e=np.eye(8)
W=[np.kron(L,e),np.kron(e,L)]
T=[phi(X,t) for X in W]
P6=np.kron(P,P)
Z=np.kron(N,N)
rho=phi(outer(u,u),t)
A=lambda x,W:np.vdot(x,phi(adj(W)@W+W@adj(W),t)@x).real
def H(x,Y):
    v=phi(outer(x,x),t)
    return v@Y+Y@v-2*phi(outer(phi(Y,t)@x,x),t)
def D(Y):return phi(adj(Y)@Y+Y@adj(Y),t)-2*adj(phi(Y,t))@phi(Y,t)
def f(x,Y):return np.vdot(x,D(Y)@x).real
def spectral(W):
    return (P6.T@W@P6).reshape(8,8,8,8).transpose(0,2,1,3).reshape(-1)
def unspectral(x):
    return P6@x.reshape(8,8,8,8).transpose(0,2,1,3).reshape(64,64)@P6.T
def local(i,x):return np.kron(x,a) if i==0 else np.kron(a,x)
cols=[]
for i in range(2):
    for mult,base in [(1,R),(1j,I)]:
        for x in [local(i,y) for y in base.T]+list(Z.T):
            y=mult*x
            val=(H(u+y,W[i])-H(u-y,W[i]))/2
            cols.append(spectral(val)/mult)
            assert abs(np.vdot(u,y))<4e-15
eps=np.max(abs(np.stack(cols,axis=1)-G[:,64:]))
assert eps<1e-12
C=np.stack([spectral(phi(outer(x,u),t)) for x in np.eye(64)],axis=1)
assert np.max(abs(C-G[:,:64]))<1e-12
print('columns 64+206 max errors',np.max(abs(C-G[:,:64])),eps)
# Also verify orthogonality to all nine one-site LU tangents and phase.
sig=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
tangents=np.column_stack([1j*a]+[1j*np.kron(np.kron(np.eye(2**j),op),np.eye(2**(2-j)))@a for op in sig for j in range(3)])
def realify(x):return np.vstack([x.real,x.imag])
normal=np.column_stack([R,1j*I])
assert np.linalg.matrix_rank(realify(tangents))==10
assert np.linalg.matrix_rank(realify(normal))==5 and np.max(abs((adj(tangents)@normal).real))<1e-13
assert np.max(abs(adj(a)@normal))<1e-13
vals=np.diag(P6.T@rho@P6).real
l=np.array([vals[8*i+m]+vals[8*j+n] for i in range(8) for j in range(8) for m in range(8) for n in range(8)])
di=(1-r)*l-s
Cp=C@pr
HH=np.eye(64)*.5-adj(Cp)@(Cp/di[:,None])
rng=np.random.default_rng(9073281)
rnd=lambda shape:rng.normal(size=shape)+1j*rng.normal(size=shape)
errors=[]
for j in range(48):
    x,y=rng.normal(size=(2,5))
    g=rnd(49)
    if j%5==1:x*=0
    if j%5==2:y*=0
    if j%5==3:g*=0
    if j%5==4:x*=0;y*=0
    c=unit(rnd(2))
    if j%7==0:c=np.array([1.,0.])
    elif j%7==1:c=np.array([0.,1.])
    Y=[local(0,normal@x),local(1,normal@y)]
    z=Z@g
    w=[Y[i]+z for i in range(2)]
    xi=sum(Y)+z
    W0=sum(m*X for m,X in zip(c,W))
    g0=(H(u+xi,W0)-H(u-xi,W0))/2
    J=sum(abs(c[i])**2*(3*A(w[i],W[i])+1.5*np.vdot(w[i],w[i]).real) for i in range(2))
    b=spectral(g0)
    opt=(b+Cp@np.linalg.solve(HH,adj(Cp)@(b/di)))/di
    xy=np.concatenate([m*np.r_[p[:4],g.real,p[4],g.imag] for p,m in zip([x,y],c)])
    sh=np.vdot(xy,E@xy)
    err1=abs(sh-(f(xi,W0)-k*J-np.vdot(b,opt)))
    X=unspectral(opt)
    eq=(1-r)*(rho@X+X@rho)-s*X-2*phi(outer(pr@phi(X,t)@u,u),t)
    err2=np.linalg.norm(eq-g0)
    xi=unit(xi)
    X=unit(rnd((64,64)))
    X=X-np.eye(64)*np.vdot(u,phi(X,t)@u)-sum(2*m*Wi for m,Wi in zip(adj(V)@phi(X,t)@u,W))
    assert np.linalg.norm((np.eye(64)-pr)@phi(X,t)@u)<1e-13
    ds=.08
    q2=f(u,X)+f(xi,W0)+2*np.vdot(X,g0).real/np.linalg.norm(sum(Y)+z)
    q3=2*(np.vdot(xi,D(X)@u)+np.vdot(X,H(xi,W0))).real
    err3=abs(f(u+ds*xi,W0+ds*X)-ds**2*(q2+ds*q3+ds**2*f(xi,X)))
    assert max(err1,err2,err3)<1e-10
    errors.append([err1,err2,err3])
print('48 mixed tests (Schur, inverse, quartic) max errors',np.max(errors,axis=0))
print('DIRECT CHECK PASS')
