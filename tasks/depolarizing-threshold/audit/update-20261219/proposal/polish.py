from check import *
def polish(src,out,wt,eps,steps,f=1.75):
 a=dict(np.load(src+'.npz'))
 C=Trial()
 os.environ['WT']=wt
 scale=metric(C)
 g,A=directions(C,float(a['q']))
 A=A[:6]
 g=scale(g)-eps*C.I
 Q,R=np.linalg.qr(np.stack([scale(v) for v in A]).T,mode='reduced')
 def proj(x):return x-Q@(Q.T@x)
 ps=[scale(a['p'+str(j)],j//2) for j in range(4)]
 ps[0]-=proj(C.adj(ps)-g)
 X=ps
 T=C.adj(X)
 best=-10.
 st=time.time()
 for it in range(steps+1):
    p,L=zip(*(C.plus(x,h//2) for h,x in enumerate(X)))
    y=C.adj(p)-g
    z=proj(2*y+g-T)*.25
    if it<=4 or it%10==0 or it==steps:
        p0=scale(p[0]-proj(y)+eps*C.I,0,-1)
        low=C.extrema(p0,0)
        print(it,'low',low,'res',np.linalg.norm(proj(y)),'sec',round(time.time()-st,2),flush=True)
        if low>best:
            coeff=np.linalg.solve(R,Q.T@y)
            best=low
            np.savez(out+'.npz',q=a['q'],eps=eps,u=coeff,ids=np.arange(6),**{'p'+str(k):scale(x,k//2,-1) for k,x in enumerate(p)})
        if low>1.e-9:break
    X=[(1-f)*x+f*(a0-b) for x,a0,b in zip(X,p,C.images(z))]
    T=(1-f)*T+f*(y+g-4*z)
    if it%50==49:T=C.adj(X)
if __name__=='__main__':polish(*sys.argv[1:4],float(sys.argv[4]),int(sys.argv[5]))
