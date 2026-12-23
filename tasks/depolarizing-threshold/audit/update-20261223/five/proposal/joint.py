"""Numerical attempt at the endpoint with a triple-support localizer."""
import os
os.environ['PRICE']='0'
from multiplier import *
if not __debug__:raise SystemExit('enable assertions')
q=.22139222157712458061741315580171
def correction(C,delta):
 h=C.tup
 s=np.array([scalar[j][i] for j,i,k in labels],bool)[h]
 oddb=np.array([odd[j][i] for j,i,k in labels],int)[h]
 P=np.trace(B,axis1=1,axis2=2)[h].prod(axis=1)
 mask=(s.sum(axis=1)==2)
 diff=2*((oddb*s).sum(axis=1)%2)
 return C.MT@(C.weights*P*mask*diff),C.MT@(C.weights*P*mask*delta)
def main(src,n):
 C=Trial()
 g,A,ids=directions2(C,q,'all')
 a=np.load(src+'.npz',allow_pickle=False)
 Q,R=np.linalg.qr(A.T)
 def proj(v):return v-Q@(Q.T@v)
 d0,d1=correction(C,3.721e-13)
 print('q',q,'directions',len(A),'normalization',np.linalg.norm(Q.T@Q-np.eye(len(A))),flush=True)
 assert np.min(np.abs(np.diag(R)))>1.e-6
 # The difference in the two scalar scales is real. Float iteration
 # can lose d1. Check both d1 and a deliberately larger relaxed cut.
 print('linear entropy term, offset',np.linalg.norm(d0),np.linalg.norm(d1),flush=True)
 for radius,lmb in [(0.,0.),(3.721e-13,1e-6),(3.721e-13,1e-5),(.02,1e-5)]:
    z=correction(C,radius)
    base=g-lmb*z[0]+lmb*z[1]
    x=[a['p'+str(j)].copy() for j in range(4)]
    x[0]-=proj(C.adj(x)-base)
    T=C.adj(x); best=-1.;f=1.85
    for i in range(n+1):
        p,L=zip(*(C.plus(t,h//2) for h,t in enumerate(x)))
        y=C.adj(p)-base
        z=.25*proj(2*y+base-T)
        if i in (0,10,50,100,n) or i%25==0:
            err=proj(y)
            low=C.extrema(p[0]-err,0)
            best=max(low,best)
            if i in (0,50,n):
                print('delta',radius,'lambda',lmb,i,'res',np.linalg.norm(err),'least',low,'best sampled',best,flush=True)
        x=[(1-f)*t+f*(p0-b) for t,p0,b in zip(x,p,C.images(z))]
        T=(1-f)*T+f*(y+base-4*z)
        if i%50==49:T=C.adj(x)
    coef=np.linalg.solve(R,Q.T@y)
    print('B min',C.extrema(C.R@lift(C,coef),0),flush=True)
if __name__=='__main__':main(sys.argv[1],int(sys.argv[2]))
