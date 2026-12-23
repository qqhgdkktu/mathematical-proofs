from multiplier import *
def repair(src,dest,eps,n,q=None):
 a=np.load(src+'.npz');C=Trial()
 if q is None:q=float(a['q'])
 g,A,ids=directions2(C,q,'all')
 os.environ['WT']=os.getenv('REPAIR','1,1,1,1,1')
 scale=metric(C)
 g=scale(g)-eps*C.I
 B0=np.stack([scale(v) for v in A]).T
 Q,R=np.linalg.qr(B0)
 print(src,q,eps, np.min(abs(np.diag(R))),flush=True)
 def proj(x):return x-Q@(Q.T@x)
 x=[scale(a['p'+str(j)],j//2) for j in range(4)]
 x[0]-=proj(C.adj(x)-g)
 T=C.adj(x)
 st=time.time();best=-1
 f=1.85
 for i in range(n+1):
    p,L=zip(*(C.plus(t,h//2) for h,t in enumerate(x)))
    y=C.adj(p)-g
    z=proj(2*y+g-T)*.25
    if i<6 or i%10==0 or i==n:
        p0=scale(p[0]-proj(y)+eps*C.I,0,-1)
        low=C.extrema(p0,0)
        coef=np.linalg.solve(R,Q.T@y)
        print(i, 'res %.4g low %.6g sec %.1f'%(np.linalg.norm(proj(y)),low,time.time()-st),flush=True)
        if low>best:
            best=low
            np.savez(dest+'.npz',q=q,eps=eps,u=coef,ids=np.arange(len(coef)),**{'p'+str(k):scale(t,k//2,-1) for k,t in enumerate(p)})
        if low>1.3e-9:
            print('multiplier',C.extrema(lift(C,coef),0),flush=True);break
    x=[(1-f)*t+f*(p0-b) for t,p0,b in zip(x,p,C.images(z))]
    T=(1-f)*T+f*(y+g-4*z)
    if i%50==49:T=C.adj(x)
if __name__=='__main__':repair(sys.argv[1],sys.argv[2],float(sys.argv[3]),int(sys.argv[4]),*map(float,sys.argv[5:]))
