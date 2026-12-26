"""Rigorous two-sided interval for the best Schur value at a fixed input.
The same input and all orthogonal directions are retained after each deletion."""
from certify import q, ctx, arb, acb_mat, np, mat, adj, adj_phi_stack
from six import cuts, unit
from fractions import Fraction as F
from state import root
def enclose(C,u,k,limit,lower=None):
    n=(adj(u)*u)[0,0].real
    assert n>0
    d=1<<k
    rho=acb_mat(d,d,(C*u).entries())
    # Eigenvectors and Cholesky factors only suggest witnesses.
    R=np.array(rho.tolist(),complex)
    l,P=np.linalg.eigh(R)
    M=np.array(C.tolist(),complex).T.reshape(64,d,d)
    D=P.conj().T
    X=P@((D@M@P)/(l[:,None]+l[None,:]))@D
    W=[mat(r) for r in X]
    Y=acb_mat(64,d*d,[z for m in W for z in m.entries()]).transpose()
    E=C-acb_mat(64,d*d,[z for m in W for z in (rho*m+m*rho).entries()]).transpose()
    L=adj(C)*Y+adj(Y)*E-u*adj(u)/(2*n)
    U=L+adj(E)*E/(2*(2*q/3)**k*n)
    if lower is not None:
        z=np.linalg.eigh(np.array(L.tolist(),complex))[1][:,-1:]
        v=mat(z)
        assert (adj(v)*v)[0,0].real>0
        assert (adj(v)*L*v)[0,0].real>lower*(adj(v)*v)[0,0].real
    H=mat(np.eye(64))*limit-U
    A=np.array(H.tolist(),complex)
    B=mat(np.linalg.inv(np.linalg.cholesky((A+A.T.conj())/2)))
    G=B*H*adj(B)
    margin=min(G[i,i].real-sum(abs(G[i,j]) for j in range(64) if i!=j) for i in range(64))
    assert margin>0
    return float(margin)
def ratio(z):
    x=F(z)
    return arb(x.numerator)/x.denominator
def check(x,lo,hi,floor):
    u=mat(x[:,None]);C=adj_phi_stack(u)
    e=enclose(C,u,6,ratio(hi),ratio(lo))
    print('strict full',lo,hi,'margin',e,flush=True)
    for j,ix in enumerate(cuts):
        a,b=ix.T
        sub=acb_mat(1024,64,[C[64*int(a[r])+int(a[s]),t]+C[64*int(b[r])+int(b[s]),t]
                     for r in range(32) for s in range(32) for t in range(64)])
        cut=ratio(lo)-ratio(floor)
        e=enclose(sub,u,5,cut)
        print('delete',j,'upper',float(cut),'margin',e,flush=True)
