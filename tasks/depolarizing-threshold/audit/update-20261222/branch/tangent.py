from state import root,orbits
from schur import phi,unit,np
import scipy.linalg as la
q,z,*w=map(float,root())
a=unit(np.array([0,1,1,0,1,0,0,z]))
L=np.einsum('kij,k->ij',orbits,w)
L/=np.linalg.norm(2*phi(L)@a)
F=phi(L); v=2*F@a
rho=phi(np.outer(a,a))
lam,U=np.linalg.eigh(rho)
X=la.null_space(a[None,:]).T
X=np.vstack((X,np.zeros((8,8))))
Y=np.vstack((np.zeros((7,8)),np.eye(8)))
C=phi(X[:,:,None]*a)
D=phi(Y[:,:,None]*a)-C@L-L@C
Ct=C.transpose(0,2,1)
E=phi(v[:,None]*X[:,None,:])-Ct@L-L@Ct
D=(U.T@D@U).reshape(15,-1).T
E=(U.T@E@U).reshape(15,-1).T
M=np.block([[D,E],[E,D]])
s=(lam[:,None]+lam).ravel()
d=(lam[:,None]-lam).ravel()
S=np.r_[s,s]; T=np.r_[d,-d]
B=X@phi(L.T@L+L@L.T)@X.T+.5*Y@Y.T-Y@F@X.T-X@F.T@Y.T
def J(t):
    return M.T@(M/(S+t*T)[:,None])
def R(t,P):
    return la.block_diag(B+t/(1-t)*P,B-t/(1+t)*P)-J(t)
def eig(A):return np.linalg.eigvalsh(A)
if __name__=='__main__':
    print(eig(B),eig(R(0,B)))
    for k in [0,.2,.4,.6,.8,1]:
        print(k,[round(float(eig(R(t,k*B))[0]),8) for t in [.001,.1,.25,.5,.75,.9,.98,.99999]])
    print('impossible if negative',eig(B-J(1)[15:,15:]))
    for sign in [1,-1]:
        print(eig(B-(D+sign*E).T@((D+sign*E)/s[:,None])))
