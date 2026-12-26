import os
os.environ['PRICE']='0'
from check import *
def energy(c,q,cut=3,reverse=False):
 a,b,d,e=target(q)
 if reverse:a,d=b,e
 h=c.tup
 U=[1.]
 for r in range(5):
    u=d[h[:,r]];v=a[h[:,r]]-u
    U=[x*u+y*v for x,y in zip(U+[0.],[0.]+U)]
 return c.MT@(np.sum(U[cut:],axis=0)*c.weights)
def projw(c,cut):
 w=np.array([not scalar[j][r] for j,_,r in labels])[c.tup].sum(axis=1)
 return c.MT@(c.weights*np.trace(B,axis1=1,axis2=2)[c.tup].prod(axis=1)*(w>=cut))
def run(q,lam,eps,n,src,dest):
 c=Trial()
 g=c.target(q)
 k=int(os.environ["ORDER"])
 if k<0:E=projw(c,-k)-projw(c,1-k)
 else:E=energy(c,q,k)-(energy(c,q,k+1) if os.getenv("TAIL")!="1" else 0)
 assert np.linalg.norm(g-energy(c,q,1)-energy(c,q,1,True)-c.MT@((np.prod(target(q)[3][c.tup],axis=1)-np.prod(target(q)[2][c.tup],axis=1))*c.weights))<1e-8
 scale=metric(c)
 target0=g+lam*E
 cf=scale(target0-eps*c.I)
 if src=='none':x=[cf.copy(),*map(np.zeros_like,c.ii[1:])]
 else:
    a=np.load(src+'.npz')
    x=[scale(a['p'+str(j)],j//2) for j in range(4)]
    if 'z' in a and os.getenv('Z'):
        z0=scale(a['z'],0,-1)*float(os.getenv('Z'))
        x=[v-w for v,w in zip(x,c.images(z0))]
    else:x[0]+=cf-c.adj(x)
 T=c.adj(x); best=-1.;f=1.86
 start=time.time()
 for i in range(n+1):
    p,L=zip(*(c.plus(t,h//2) for h,t in enumerate(x)))
    y=c.adj(p)-cf
    z=.25*(2*y+cf-T)
    if i in (0,1,5,10,20,50,n) or i%100==0:
        low=c.extrema(scale(p[0]-y,0,-1),0)+eps
        print(i,'res',np.linalg.norm(y),'low',low,'dual',z@cf/(z@scale(c.I))+eps,'s',time.time()-start,flush=True)
        if low>best or i==n:
            best=max(low,best)
            np.savez(dest+'.npz',q=q,eps=eps,lam=lam,z=scale(z),**{'p'+str(k):scale(t,k//2,-1) for k,t in enumerate(p)})
    x=[(1-f)*t+f*(p0-b) for t,p0,b in zip(x,p,c.images(z))]
    T=(1-f)*T+f*(y+cf-4*z)
    if i%50==49:T=c.adj(x)
if __name__=='__main__':run(float(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4]),sys.argv[5],sys.argv[6])
