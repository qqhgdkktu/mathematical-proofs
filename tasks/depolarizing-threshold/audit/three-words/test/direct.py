"""Numerical audit of the full affine minimum, independently of Pauli block formulas."""
from math import sqrt
import numpy as np
from scipy.linalg import solve
from scipy.optimize import brentq
t=53/75
def Phi(X):
    X=X.copy()
    d=X.shape[-1]
    for i in range(d.bit_length()-1):
        m=1<<i
        V=X.reshape(-1,d//(2*m),2,m,d//(2*m),2,m)
        Tr=(1-t)/2*(V[:,:,0,:,:,0,:]+V[:,:,1,:,:,1,:])
        X*=t
        V[:,:,0,:,:,0,:]+=Tr;V[:,:,1,:,:,1,:]+=Tr
    return X
def H(u):
    d=len(u)
    rho=Phi(np.outer(u,u))
    I=np.eye(d)
    C=Phi(I[:,:,None]*u[None,None,:]).reshape(d,d*d)
    return np.kron(I,rho)+np.kron(rho,I)-2*C.T@C
def constraints(d):
    I=np.eye(d)
    X=I[np.arange(d)^1,:]
    return np.stack((I.ravel(),X.ravel()),axis=1)/d
def shift(A):
    B=constraints(int(sqrt(len(A))))
    return np.block([[A,B],[B.T,np.zeros((2,2))]])
def minimum(u):
    A=shift(H(u))
    b=np.zeros(len(A));b[-1]=1
    v=solve(A,b,assume_a='sym')
    return -v[-1],v[:-2]
def triple(z):return np.array([0.,1.,1.,0.,1.,0.,0.,z])
z=brentq(lambda z:minimum(triple(z))[0],.68,.7,xtol=1.e-15)
a=triple(z)
b=np.eye(8)[0]
W=minimum(a)[1].reshape(8,8)
J=[]
for count in (1,2,4):
    u=np.kron(np.eye(count)[0],a)
    w=np.kron(np.eye(count),W).ravel()
    bs=[np.kron(np.eye(count)[i],b) for i in range(min(count,3))]
    A=H(u)
    R=shift(A)
    assert np.linalg.norm(A@w)<1.e-11 and np.linalg.norm(constraints(len(u)).T@w-[0,1])<1.e-11
    terms=[]
    for v in bs:
        c=(H(u+v)-H(u-v))@w/2
        y=solve(R,np.r_[c,0.,0.],assume_a='sym')
        gain=c@y[:-2]
        terms.append((gain, w@H(v)@w-gain))
        assert np.linalg.norm(y[-2:])<1.e-11
    print(count,'gains,J',terms,flush=True)
    J=terms
assert abs(J[0][1]-J[1][1]-.3422516)<5.e-8
for e in (.01,.005):
    def u5(z):
        return np.kron([1,0,0,0],triple(z))+e*np.kron([0,1,1,0],b)
    root=brentq(lambda z: minimum(u5(z))[0],z-.02,z+.02,xtol=1.e-15)
    u=u5(root)
    h,w=minimum(u)
    x=minimum(u[:16]+u[16:])[0]
    y=minimum(u[:16]-u[16:])[0]
    print('e,z,h,min_X+ /e²,min_X- /e²',e,root,h,x/e**2,y/e**2)
    assert x>0 and y>0 and abs(x/e**2-(J[0][1]-J[1][1]))<.001
    for bit in (1,2,4):
        for v in (0,bit):
            tsub=u[np.arange(32)&bit==v]
            evals=np.linalg.eigvalsh(H(tsub))
            assert abs(evals[0])<1.e-12 and evals[1]>.00001
    print("Z slices positive")
