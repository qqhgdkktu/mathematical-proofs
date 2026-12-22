"""Numerical proposal only. Soft minimum-change projection in the 4-slot invariant algebra."""
from inputs import *
from pathlib import Path
import time,os
def run(q,src,dest,n,eps=4e-9,reg=.04,clip=2e-9):
 t=time.time();C=Trial()
 a=np.load(src+'.npz')
 g,D=directions(C,q)
 col0,b0,idx=input_dirs(C,q)
 col=np.column_stack((D[:2].T,col0[:,105:]))
 if len(a['u'])==105:
    _,old,_=directions2(C,q,'all')
    offset=a['u']
    g+=offset@old
    base=lift(C,offset)
    u=np.zeros(len(alg.words())+col.shape[1])
 else:
    offset=a['offset']; _,old,_=directions2(C,q,'all')
    g+=offset@old
    base=lift(C,offset);u=a['u'].copy()
 A,Y=matrices(C,q)
 A=sp.hstack((col,A),format='csr')
 Y=sp.hstack((sp.csr_matrix((len(C.I),2)),b0,Y),format='csr')
 norm=np.r_[np.linalg.norm(col[:,:2],axis=0),np.sqrt(Y.power(2).sum(axis=0).A1)[2:]]
 A=A.multiply(1/norm).tocsr()
 Y=Y.multiply(1/norm).tocsr()
 u*=norm
 os.environ['WT']=os.getenv('REPAIR','1,1,1,1,1')
 scale=metric(C)
 I0=scale(C.I)
 wt=np.array([0.,*map(float,os.getenv('WT').split(','))])
 U=np.array([wt[5-np.array([scalar[row[0]][row[j]] for row in labels],int)[C.tup].sum(axis=1)] for j in (1,2)]).prod(axis=0)
 if not np.all(wt[1:]==1):
    T=C.MT@C.M.multiply(U[:,None])
    A=(T@A).tocsr();g=scale(g)
 g=g-eps*C.I
 a0=A.toarray(order='F')
 H=a0.T@a0
 L=la.cho_factor(H+reg**2*np.eye(len(H)))
 del a0
 AT=A.T.tocsr()
 print('created',q,src,reg,'t',round(time.time()-t,1),flush=True)
 def fit(z):return la.cho_solve(L,AT@z,check_finite=False)
 x=[scale(a['p'+str(j)],j//2) for j in range(4)]
 T=C.adj(x); c=g+A@u
 if 'z' in a and os.getenv('Z'):
    z=scale(a['z'],0,-1)*float(os.getenv('Z'))
    x=[w-v for w,v in zip(x,C.images(z))]
    T=C.adj(x)
 else:
    x[0]+=c-T;T=c
 best=-np.inf;f=1.76
 for i in range(n+1):
    p,L0=zip(*(C.plus(t0,h//2) for h,t0 in enumerate(x)))
    y=C.adj(p)
    r=2*y-T-c
    inc=fit(r)
    u+=f*inc
    z=.25*(r-A@inc)
    if i in (0,1,5,20) or i%50==0 or i==n:
        v=u+fit(y-g-A@u)
        err=y-g-A@v
        b=C.extrema(C.R@(base+Y@v),0)
        low=C.extrema(scale(p[0]-err+eps*C.I,0,-1),0)
        print(i, 'res %.4g low %.6g B %.6g change %.4g sec %.1f'%(np.linalg.norm(err),low,b,np.linalg.norm(v),time.time()-t),flush=True)
        if low>best or i==n or i%200==0:
            best=max(low,best)
            np.savez(dest+'.npz',q=q,eps=eps,u=v/norm,offset=offset,idx=idx,z=scale(z),**{'p'+str(k):scale(t0,k//2,-1) for k,t0 in enumerate(p)})
        if low>clip and b>0:break
    x=[(1-f)*t0+f*(p0-b) for t0,p0,b in zip(x,p,C.images(z))]
    T=(1-f)*T+f*(y-4*z)
    c=g+A@u
    if i%50==49:T=C.adj(x)
if __name__=='__main__':run(float(sys.argv[1]),sys.argv[2],sys.argv[3],int(sys.argv[4]),*map(float,sys.argv[5:]))
