from anova import *
def lowmask(C,keep):
 h=C.tup
 l,r=[np.isin(np.array([not scalar[j][row[k]] for row in labels for j in [row[0]]])[h].sum(axis=1),keep) for k in (1,2)]
 def project(x,t=0):
    m,mt=(C.M,C.MT) if t==0 else (C.LT,C.L)
    return mt@((l&r)*(m@x))
 return project
def runlow(q,eps,n,dest,keep=[1,2]):
 c=Trial()
 project=lowmask(c,keep)
 U=project(c.I)
 scale=metric(c)
 g=project(c.target(q))
 print('trace',U@U,'low',c.extrema(g,0),flush=True)
 x=[scale(g-eps*U),*map(np.zeros_like,c.ii[1:])]
 T=x[0]; cf=T.copy(); best=-1.;f=1.86
 if os.getenv('WARM'):
    a=np.load(os.getenv('WARM')+'.npz')
    p=[scale(a['p'+str(j)],j//2) for j in range(4)]
    x=[w-v for w,v in zip(p,c.images(a['z']))]; T=c.adj(x)
 start=time.time()
 for i in range(n+1):
    p,L=zip(*(c.plus(t,h//2,-0.) for h,t in enumerate(x)))
    y=c.adj(p)-cf
    z=.25*(2*y+cf-T)
    if i in (0,1,5,10,20,50,n) or i%100==0:
        low=c.extrema(scale(p[0]-y,0,-1)+c.I-U,0)+eps
        print(i,'res',np.linalg.norm(y),'low',low,'dual',z@cf/(z@scale(U))+eps,'s',time.time()-start,flush=True)
        if low>best or i==n:
            best=max(low,best)
            np.savez(dest+'.npz',q=q,eps=eps,keep=keep,z=z,**{'p'+str(k):scale(t,k//2,-1) for k,t in enumerate(p)})
        if low>eps*.25:break
    x=[(1-f)*t+f*(p0-b) for t,p0,b in zip(x,p,c.images(z))]
    T=(1-f)*T+f*(y+cf-4*z)
    if i%50==49:
        x=[project(t,k//2) for k,t in enumerate(x)];T=c.adj(x)
if __name__=='__main__':runlow(float(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]),sys.argv[4])
