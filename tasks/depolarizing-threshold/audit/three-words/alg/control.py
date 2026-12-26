"""Numerical cross-check of the two-word formulas by the unreduced channel."""
import numpy as np
from math import comb
import trial
if not __debug__:raise RuntimeError('Assertions required')
def verify(n,z,t):
    N=2**n
    h=(1-t)/2;k=1-h
    def Phi(X):
        X=X.copy()
        for i in range(n):
            m=1<<i
            V=X.reshape(-1,N//(2*m),2,m,N//(2*m),2,m)
            Tr=h*(V[:,:,0,:,:,0,:]+V[:,:,1,:,:,1,:])
            X*=t
            V[:,:,0,:,:,0,:]+=Tr
            V[:,:,1,:,:,1,:]+=Tr
        return X
    u=np.zeros(N);u[0]=np.sqrt(1-z);u[-1]=np.sqrt(z)
    rho=Phi(np.outer(u,u))
    E,U=np.linalg.eigh(rho)
    C=Phi(np.eye(N)[:,:,None]*u[None,None,:])
    V=(U.T@C@U)/np.sqrt(E[:,None]+E)
    S=np.eye(N)-2*V.reshape(N,-1)@V.reshape(N,-1).T
    trial.t=t;trial.h=h;trial.k=k
    gap=[0]+[trial.channelGap(n,m,z) for m in range(1,n)]
    a=[k**(n-i)*h**i for i in range(n+1)]
    c=(k*h)**n;j=t**n;A=a[0]+a[n]
    x=z*(1-z)
    G=c*(A*A-j*j)/(A*(c+((a[0]-a[n])**2-j*j)*x))-j*j/A
    for i in range(1,n//2+1):
        G+=(0.5 if i*2==n else 1)*comb(n,i)*c*(a[i]+a[n-i])/(c+(a[i]-a[n-i])**2*x)
    w=u[::-1].copy();w[0]*=-1
    ref=np.diag([gap[i.bit_count()] if i<N-1 else 0 for i in range(N)])+G*np.outer(w,w)
    return abs(S-ref).max()
if __name__=="__main__":
    for n in range(2,7):
        error=max(verify(n,z,t) for t in (2**-.5,.7048103712,.51,.89) for z in (0.,.00031,.17,.5,.92,1.))
        assert error<1.e-11
        print(n,error)
