"""Numerical five-site Schur complement. Inputs u have unit norm."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
Q=.22139222157712458061741315580171
T=1-4*Q/3
D=32
def unit(x):return x/np.linalg.norm(x)
a=unit(np.array([0,1,1,0,1,0,0,.0963962976678705626686338],complex))
def phi(A,t=T):
    D=A.shape[-1]
    A=A.copy(order='C')
    for s in range(D.bit_length()-1):
        k=1<<s;b=D//(2*k)
        M=A.reshape(-1,b,2,k,b,2,k)
        tr=(M[:,:,0,:,:,0,:]+M[:,:,1,:,:,1,:])*((1-t)*.5)
        A*=t
        M[:,:,0,:,:,0,:]+=tr
        M[:,:,1,:,:,1,:]+=tr
    return A
def schur(u,t=T):
    d=len(u)
    l,P=np.linalg.eigh(phi(np.outer(u,u.conj()),t))
    M=phi(np.einsum('ki,j->kij',np.eye(d),u.conj()),t)
    K=((P.T.conj()@M@P)/np.sqrt(l[:,None]+l[None,:])).reshape(d,-1).T
    e,V=np.linalg.eigh(K.T.conj()@K-.5*np.outer(u,u.conj()))
    return .5-e[-1],V[:,-1],e
