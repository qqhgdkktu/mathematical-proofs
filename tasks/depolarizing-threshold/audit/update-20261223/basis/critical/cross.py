"""Finite-difference audit of the fully complex coefficient for 6 to 9 qubits.
Uses partial traces for the direct channel and a bitwise implementation
inside multi.py for the local expression. The checks are not part of the proof.
"""
from functools import reduce
import numpy as np
import multi as old
if not __debug__: raise RuntimeError("Enable assertions")


def f(A):
    return np.array(A.tolist(),float)


def kron(xs):
    return reduce(np.kron,xs)


def outer(x,y):
    return np.outer(x,y.conj())


def adj(x):
    return x.conj().T


def phi(x):
    dim=len(x)
    for j in range(dim.bit_length()-1):
        m=2**j
        z=x.reshape(m,2,-1,m,2,dim//(m*2))
        t=z.trace(axis1=1,axis2=4)
        y=np.einsum('ijkl,ab->iajkbl',t,np.eye(2)).reshape(dim,dim)
        x=(1-2*h)*x+h*y
    return x


def unit(x):
    return x/np.linalg.norm(x)


def rand(n):
    return rng.normal(size=n)+1j*rng.normal(size=n)


from state import root
h=2*float(root()[0])/3
a=f(old.a).ravel()
L=f(old.L)
v=f(old.v).ravel()
N=f(old.N)
delta=f(old.Delta)
D,E,C=[f(Z).reshape(8,8,7) for Z in (old.D,old.E,old.C)]
rng=np.random.default_rng(202612231)


def trial(k,m,extra=True):
    # A superposition with independent complex phases and two spectator sectors.
    b=unit(rand(2**m))
    u=kron([a]*k+[b])
    g=unit(rand(k))
    W=sum(g[j]*kron([L if i==j else np.eye(8) for i in range(k)]
                      +[np.eye(len(b))]) for j in range(k))
    x=0
    rem=0
    correct=0
    wrong=0
    for active in ([False,True] if m and extra else [bool(m)]):
        A=B=0
        xx=0
        rr=0
        for rep in range(4):
            d=rand(len(b))
            d=unit(d-b*np.vdot(b,d)) if active else b
            t=phi(outer(d,b))
            xs=[unit(rand(7)) for j in range(k)]
            ys=[unit(rand(7)) for j in range(k)]
            xx+=kron([N@z for z in xs]+[d])
            rr+=kron([N@z for z in ys]+[d])
            cx=[C@z for z in xs]
            T=kron([C@z for z in ys]+[t])
            A+=T
            B+=T
            for j in range(k):
                F=kron([D@z if i==j else cx[i] for i,z in enumerate(xs)]+[t])
                G=kron([E@z.conj() if i==j else adj(cx[i])
                        for i,z in enumerate(xs)]+[adj(t)])
                bad=kron([E@z.conj() if i==j else cx[i].conj()
                          for i,z in enumerate(xs)]+[adj(t)])
                A+=g[j]*(F+G)
                B+=g[j]*(F+bad)
        x+=xx
        rem+=rr
        base=np.vdot(rr,rr).real/2
        for j in range(k):
            l=np.moveaxis(xx.reshape(*[8]*k,len(b)),j,0).reshape(8,-1)
            base+=abs(g[j])**2*np.vdot(l,delta@l).real
        rho=kron([f(old.rho)]*k+[phi(outer(b,b))])
        eig,V=np.linalg.eigh(rho)
        def loss(z):
            return np.sum(abs(adj(V)@z@V)**2/(eig[:,None]+eig))
        ca=base-loss(A)
        assert ca>.0099*base
        correct+=ca
        wrong+=base-loss(B)
    y0=2*phi(W)@u
    y=2*phi(W)@x+rem
    rho=phi(outer(u,u))
    d,V=np.linalg.eigh(rho)
    dr=phi(outer(x,u)+outer(u,x))
    rhs=phi(outer(y,u)+outer(y0,x))-dr@W-W@dr
    H=V@((adj(V)@rhs@V)/(d[:,None]+d))@adj(V)
    def score(t):
        uu=u+t*x
        vv=y0+t*y
        Z=W+t*H
        R=phi(outer(uu,uu))
        return (np.vdot(vv,vv)/2+np.vdot(Z,R@Z+Z@R)-2*np.vdot(Z,phi(outer(vv,uu)))).real
    def sec(t):
        return (score(t)+score(-t)-2*zero)/(2*t*t)
    zero=score(0)
    assert abs(zero)<1e-12
    direct=(4*sec(.125)-sec(.25))/3
    err=abs(correct-direct)
    assert err<1e-9 and direct>0
    print(k,m, "direct",direct,"error",err, "wrong transpose",abs(wrong-direct),flush=True)
    return err,abs(wrong-direct)


if __name__=='__main__':
    data=[trial(k,m) for k,m in [(2,0),(2,1),(2,2),(2,3),(3,0)] for _ in range(2)]
    assert max(z[1] for z in data)>1e-3
    print("PASS",len(data),"complex tests. Maximum error",max(z[0] for z in data))
