from bar3 import blocks,contract,extract
from build5 import *
from pathlib import Path
class Trial:
 def __init__(self):
    for p in ['M','L','R','Z0','Z1','Z2']:setattr(self,p,sp.load_npz(p+'.npz').tocsr())
    self.MT=self.M.T.tocsr();self.LT=self.L.T.tocsr()
    a=np.load('basis.npz')
    self.tup=a['tup'];self.weights=a['weights'];self.cfg=a['cfg']
    self.bs=[list(blocks(self.cfg,h)) for h in [0,1]]
    self.I=self.MT@(self.weights*np.trace(B,axis1=1,axis2=2)[self.tup].prod(axis=1))
    assert abs(self.I@self.I-1023*5984)<1e-5
    self.n=len(self.I)
    self.deg=2*sum(self.cfg[:,0]+self.cfg[:,1])
    self.ii=self.images(self.I)
    self.wt=[]
    for h in range(2):
        v=[]
        for a in self.cfg:
            if a[h]: v.extend([math.sqrt(a[2]*a[3])]*(a[h]*(a[h]+1)//2))
        self.wt.append(np.array(v))
    self.kk=np.array([odd[j][i] for j,i,k in labels])[self.tup].sum(axis=1)//2
 def target(self,q,u=(1.,1.,1.)):
    a,b,c,d=target(q)
    def lift(x):return x[self.tup].prod(axis=1)
    return self.MT@(np.array(u)[self.kk]*self.weights*sum(w*lift(x) for w,x in zip(factors,(a,b,c,d))))
 def V(self,x):
    return self.L@(self.Z2@(self.Z1@(self.Z0@(self.M@x))))
 def VT(self,x):
    return self.MT@(self.Z0@(self.Z1@(self.Z2@(self.LT@x))))
 def images(self,y):
    r=self.R@y
    return (y,r,self.V(y),self.V(r))
 def adj(self,U):
    p,q,z,w=U
    return p+self.VT(z)+self.R@(q+self.VT(w))
 def extrema(self,x,h):
    return min(np.linalg.eigvalsh(extract(x,b))[0]/a for b,a in zip(self.bs[h],[self.wt[h][b[0].start] for b in self.bs[h]]))
 def plus(self,y,h,eps=0.):
    ret=np.empty_like(y);l=10
    for b in self.bs[h]:
        W=extract(y,b)
        e,V=np.linalg.eigh(W)
        a=self.wt[h][b[0].start]
        l=min(l,e[0]/a)
        if e[0]>=a*eps:ret[b[0]]=y[b[0]]
        else:
            c=np.searchsorted(e,a*eps)
            X=V[:,:c]
            ret[b[0]]=y[b[0]]+contract((X*(a*eps-e[:c]))@X.T,b)
    return ret,l
