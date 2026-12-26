from comb import *
def choose():
 S=np.load("system.npz");A=sp.load_npz("matrix.npz").toarray()
 U=S['U'];u=S['rows']
 a=sl.solve(U,A*u[:,None])
 # priority for simple face matrices
 ns=1333
 h=np.linalg.norm(a,axis=0)
 A0=a[:,:ns]/h[:ns]
 Q,_,p=sl.qr(A0,mode='full',pivoting=True)
 Q1=Q[:,972:]
 B=Q1.T@a[:,ns:]
 d=sl.qr(B/h[None,ns:],mode='economic',pivoting=True)[2][:87]
 j=np.r_[p[:972],ns+d]
 C=a[:,j]/h[j]
 print('rank sample',np.linalg.cond(C))
 Z=C.T@U.T; Z/=np.linalg.norm(Z,axis=0)
 # select first rows w/o concern to orthonormality
 r=sl.qr(Z,mode='economic',pivoting=True)[2][:len(j)]
 i=sl.qr(A[r,:ns].T/u[r]*u[r],mode='economic',pivoting=True)[2]
 # better conditioned selection first 972 rows after normalizing
 i=sl.qr((A[np.ix_(r,j[:972])]*u[r][:,None]/h[j[:972]]).T,mode='economic',pivoting=True)[2]
 r=r[i]
 Z=A[np.ix_(r,j)]*u[r][:,None]/h[j]
 y=S['y'].copy()
 e=(S['T']-A@y)[r]*u[r]
 f=sl.solve(Z,e); print('conditioning',np.linalg.cond(Z),'error',np.linalg.norm(f),flush=True)
 y[j]+=f/h[j]
 print('new error',np.linalg.norm((S['T']-A@y)*u))
 np.savez('pivot.npz',r=r,j=j)
if __name__=='__main__':choose()
