from check import *
from boost import more
import json
from occ import conditioned
from keys import keys

def directions2(C,q,kind):
 g,A=directions(C,q)
 col=list(A[:6]);ids=list(range(6))
 if kind!='base':
    for z,i,j,v in more(C,q):
        if z in ((0,3),(1,3)) and (kind=='all' or i in list(map(int,kind))) or (kind=='all' and z==(3,4)):
            col.append(v);ids.append((z,i,j))
 if kind=='all':
    extra=dict(conditioned(C,q))
    for k in keys:
        col.append(extra[k]);ids.append(k)
 return g,np.stack(col),ids

def evolve(q,kind,n,src,dest,eps,fac,f):
 a=np.load(src+'.npz');C=Trial()
 g,A,ids=directions2(C,q,kind)
 scale=metric(C)
 g=scale(g)-eps*C.I
 B0=np.stack([scale(v) for v in A]).T
 Q,R,ip=la.qr(B0,mode='economic',pivoting=True)
 r=np.count_nonzero(abs(np.diag(R))>1.e-7); Q=Q[:,:r].copy()
 print('shape',B0.shape,r,'min',np.min(abs(np.diag(R))) ,flush=True)
 V=la.pinv(B0,atol=1.e-7)
 def proj(x):return x-Q@(Q.T@x)
 x=[scale(a['p'+str(j)],j//2) for j in range(4)]
 if fac>0:
    for j in range(4):
        x[j]+=fac*scale(a['x'+str(j)]-a['p'+str(j)],j//2,-1)
 else:x[0]-=proj(C.adj(x)-g)
 T=C.adj(x)
 st=time.time();best=-1
 for i in range(n+1):
    p,L=zip(*(C.plus(t,h//2) for h,t in enumerate(x)))
    y=C.adj(p)-g
    z=proj(2*y+g-T)*.25
    if i in (0,1,3,7,15,30,50) or i%100==0 or i==n:
        p0=scale(p[0]-proj(y)+eps*C.I,0,-1)
        low=C.extrema(p0,0)
        coef=V@y
        budgets=sum(np.max(abs(coef[j:j+5])) for j in range(6,len(coef),5))
        print(i, 'res %.4g low %.6g dual %.5g shift %.6g coeff '%(np.linalg.norm(proj(y)),low,np.linalg.norm(z),z@g/(z@C.I)),np.round(coef[:6],4), 'extra %.5g %.5g sec %.1f'%(budgets,sum(abs(coef[6:])),time.time()-st),flush=True)
        if i==n or i%400==0 or low>best:
            best=max(low,best)
            np.savez(dest+'.npz',q=q,eps=eps,kind=kind,u=coef,ids=np.arange(len(coef)),z=scale(z),**{'x'+str(k):scale(t,k//2,-1)+scale(x[k]-t,k//2)/(fac or 1) for k,t in enumerate(p)},**{'p'+str(k):scale(t,k//2,-1) for k,t in enumerate(p)})
        if low>2.e-9 and 1+min(coef[2:6])>budgets:break
    x=[(1-f)*t+f*(p0-b) for t,p0,b in zip(x,p,C.images(z))]
    T=(1-f)*T+f*(y+g-4*z)
    if i%50==49:T=C.adj(x)
if __name__=='__main__':evolve(float(sys.argv[1]),sys.argv[2],int(sys.argv[3]),sys.argv[4],sys.argv[5],*map(float,sys.argv[6:]))
