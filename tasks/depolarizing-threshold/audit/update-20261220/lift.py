"""Four-copy cut. Each word is a product of swaps on individual qubits.
Sites and copies start at 0. Keys (i,a,b) swap site i in copies a and b.
The fourth copy is an identity extension of the global three-copy proof.
"""
from geometry import R0 as r, TAU, F, it
from collections import defaultdict
import numpy as np
if not __debug__: raise RuntimeError("Enable assertions")
FLOOR=F(1,10**10)
RATE=F(1,10**14)
I={():F(1)}
def add(*terms):
    out=defaultdict(F)
    for c,poly in terms:
        for word,t in poly.items():
            out[word]+=c*t
    return {word:t for word,t in sorted(out.items()) if t}
def times(*args):
    out=I
    for op in args:
        z=defaultdict(F)
        for word,c in out.items():
            for v,d in op.items():
                t=tuple(sorted(word+v))
                assert len({(i,k) for i,a,b in t for k in (a,b)})==len(t)*2
                z[t]+=c*d
        out=z
    return out
def S(i,a,b):
    return {((i,a,b),):F(1)}
def A(i,a,b):
    return add((2,S(i,a,b)),(-1,I))
def cut(T):
    """G_T - tau. No implicit symmetrization over copies needed."""
    assert len(set(T))==len(T)==3
    P=times(*(S(i,0,1) for i in T))
    C=times(*(A(i,0,k+1) for k,i in enumerate(T)))
    out=add((F(1,2)-TAU,I),(-F(1,2),P),(1/(2*r**3),C))
    for i in T:
        X=A(i,0,1); X2=times(X,A(i,2,3))
        out=add((1,out),(F(3,5),I),((F(1,12)-F(6,5))/r**2,X),((F(1,12)+F(3,5))/r**4,X2))
    return out

def certificate():
    # Component on each Pauli support T is FLOOR * I - RATE * (G_T - tau).
    # All other supports have only FLOOR * I. Each word is a Hermitian unitary.
    tot=0
    bounds=[]
    for T in it.combinations(range(5),3):
        h=cut(T)
        b=sum(map(abs,h.values()))
        assert b<2200 and RATE*b<FLOOR
        bounds.append(b)
        tot+=len(h)
    assert len(bounds)==10
    print('FOUR COPY OPERATOR PASS',tot,'terms, norm bound < 2200, margin >=',FLOOR-2200*RATE)

def direct(rho):
    """Evaluate G on a normalized three-qubit reduced density."""
    mats=[]
    x=[]
    for i in range(3):
        H=rho.reshape((2,)*6)
        order=(i,)+tuple(k for k in range(3) if k!=i)
        H=H.transpose(order+tuple(k+3 for k in order)).reshape(2,4,2,4)
        R=2*np.trace(H,axis1=1,axis2=3)-np.eye(2)
        mats.append(R)
        x.append(np.vdot(R,R).real/(2*float(r)**2))
    x=np.array(x)
    E=np.sum(x+x**2)/6+np.trace(rho@np.kron(np.kron(*mats[:2]),mats[2])).real/float(r)**3
    return (1-np.vdot(rho,rho).real)/2+.6*((x-1)@(x-1))+E/2

def test():
    # Independent trace calculation with literal bit permutations, including
    # complex mixed three-site states. No construction of a dense 4096^2 array.
    rng=np.random.default_rng(20261220)
    grid=np.arange(4096).reshape((2,)*12)
    rows=grid.ravel()
    cases=[]
    for rank in [1,2,4,8]:
        A=rng.normal(size=(8,rank))+1j*rng.normal(size=(8,rank))
        cases.append(A@A.conj().T/np.vdot(A,A).real)
    from geometry import Z0
    for z in [float(Z0),0.,1.]:
        u=np.array([0,1,1,0,1,0,0,z])
        cases.append(np.outer(u,u)/(u@u))
    err=0.
    for rho in cases:
        out=0.
        for key,c in cut(range(3)).items():
            M=grid
            for i,a,b in key:
                M=M.swapaxes(3*a+i,3*b+i)
            col=M.ravel()
            pr=1
            for k in [1,8,64,512]:
                pr=pr*rho[(rows//k)%8,(col//k)%8]
            out+=float(c)*np.sum(pr)
        err=max(err,abs(out-direct(rho)+float(TAU)))
    assert err<1e-11
    print('Swap trace cross-check',len(cases),'max error',err)
if __name__=='__main__':
    certificate()
    test()
