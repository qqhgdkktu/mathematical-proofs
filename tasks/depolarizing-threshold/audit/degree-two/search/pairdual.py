from face import *
def groups(d):return list(blocks(np.stack([d,d]).T,0))
def run(eps=1e-4,n=2500,name='try',src='none',mu=0.):
 meta=np.load('pairmeta.npz')
 d,wt,I,T,P=[meta[k] for k in ['d','scale','ident','T','pinv']]
 T=T-mu*meta['n2']
 A=sp.load_npz('pairA.npz').tocsr()
 AT=A.T
 bs=groups(d)
 assert np.max(abs(sum(np.trace(extract(I,b)) for b in bs)))>0
 def adjust(y):return AT@(P@y)
 def project(X):
    ret=X.copy()
    for b in bs:
        D=extract(X,b)
        s,Z=np.linalg.eigh(D)
        if s[0]<0:
            k=np.searchsorted(s,0)
            ret[b[0]]-=contract((Z[:,:k]*s[:k])@Z[:,:k].T,b)
    return ret
 def margin(X):
    return min(np.linalg.eigvalsh(extract(X,b))[0]/a for b,a in zip(bs,wt))
 def check(X):
    mar=np.array([np.linalg.eigvalsh(extract(X,b))[0]/a for b,a in zip(bs,wt)])
    print('margin',np.minimum.reduceat(mar,np.cumsum(np.r_[0,meta['dims'][:-1]])),flush=True)
 start=time.time()
 F=T-eps*(A@I)
 x=adjust(F) if src=='none' else np.load(src+'.npz')['X']-eps*I
 best=-100.
 print('start',n,eps,mu,len(x),margin(x),flush=True)
 for i in range(n+1):
    y=project(x)
    r=A@y-F
    if i in (0,1,5,10,20,50,n) or i%100==0:
        X=y-adjust(r)+eps*I
        m=margin(X)
        print(i,'res',np.linalg.norm(r),'min',m,'eq',np.linalg.norm(T-A@X),'sec',round(time.time()-start,2),flush=True)
        if True:
            best=m
            np.savez(name+".npz",X=X,eps=eps,mu=mu,i=i,r=r,z=P@(F-A@x),rr=P@r)
        if m>eps*.75:break
    z=adjust(A@(2*y-x)-F)
    x+=1.85*(y-x-z)
 check(X)
if __name__=='__main__':run(float(sys.argv[1]),int(sys.argv[2]),sys.argv[3],sys.argv[4],float(sys.argv[5]))
