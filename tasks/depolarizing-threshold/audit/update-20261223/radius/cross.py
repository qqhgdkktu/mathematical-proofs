"""Independent finite tests of the split and phase conventions (not a proof)."""
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'six'))
from pair import phi,T
if not __debug__:raise SystemExit("Enable assertions")
rng=np.random.default_rng(2026122311)
def draw(*shape):
    X=rng.normal(size=shape)+1j*rng.normal(size=shape)
    return X/np.linalg.norm(X)
def H(x,y,L):
    B=np.outer(x,y.conj())
    R=phi(B)
    return R@L+L@R-2*phi(phi(L)@B)
def split(N,b,c):
    B=phi(np.outer(b,b.conj()))
    D=len(b);d=len(c)
    A=N.reshape(D,d,D,d)
    return np.einsum('ij,jail->al',B,A)
def cost(u,Y):
    return np.vdot(Y,H(u,u,Y)).real
def run():
    err=wrong=0.
    for k,m,limit in [(1,3,.00011),(1,4,9.4e-6),(2,3,9e-7)]:
        D,d=2**k,2**m
        for trial in range(20):
            b,c=draw(D),draw(d)
            v=np.kron(b,c)
            z=(np.eye(D)-np.outer(b,b.conj()))@draw(D,d)@(np.eye(d)-np.outer(c.conj(),c))
            z=z.ravel()/np.linalg.norm(z)
            N=draw(D*d,D*d)
            L=split(N,b,c)
            X=np.kron(np.eye(D),L)
            Y=N-X
            E=[abs(cost(v,N)-cost(c,L)-cost(v,Y)),abs(np.vdot(X,H(v,v,Y))),abs(np.vdot(v,z))]
            assert cost(v,Y)>=limit*np.linalg.norm(Y)**2
            A=H(z,v,X)+H(v,z,X)
            tmp=np.zeros_like(A)
            for x,y in zip(np.eye(D),z.reshape(D,d),strict=True):
                P=phi(np.outer(x,b.conj()))
                tmp+=np.kron(P,H(y,c,L))+np.kron(P.conj().T,H(c,y,L))
            E.append(np.linalg.norm(tmp-A))
            wrong=max(wrong,np.linalg.norm(tmp-H(z.conj(),v,X)-H(v,z.conj(),X)))
            K=2*((1+T)/2)**m
            assert np.linalg.norm(A)<=T*K*np.linalg.norm(L)
            for tau in [0.,1.e-5,.31,1.]:
                u=np.sqrt(1-tau)*v+np.sqrt(tau)*z
                R=(1-tau)*H(v,v,X)+np.sqrt((1-tau)*tau)*tmp+tau*H(z,z,X)
                E.extend([np.linalg.norm(H(u,u,X)-R),abs(cost(u,X)-(1-tau)*cost(c,L)-tau*cost(z,X))])
            err=max(err,*E)
    assert err<1e-12 and wrong>.001
    print('PASS 60 splits, four tails, maximum discrepancy',err,'wrong conjugation',wrong)
if __name__=='__main__':run()
