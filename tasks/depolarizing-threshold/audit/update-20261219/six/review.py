"""Recompute all saved six-site objectives and cut floors at q3, in double precision."""
from search import *
if not __debug__:raise SystemExit('Assertions required')
def saved():
    A=[];U=[]
    for seed,n in ((19269,80),(19271,160)):
        d=np.load('escape%d.npz'%seed)
        R,X=d['rows'],d['u']
        assert X.shape==(3*n,64) and R.shape==(3*n,10)
        assert np.array_equal(R[:,:2],list(itertools.product(range(n),range(3))))
        A.append(R);U.append(X)
    return np.vstack(A),np.vstack(U)
if __name__=='__main__':
    A,U=saved()
    err=0.;values=[]
    for i,(r,u) in enumerate(zip(A,U)):
        assert abs(np.linalg.norm(u)-1)<1e-12
        h=ent(u)[0]
        gap,v,e=exact(u)
        score=objective(np.stack([u,v]).ravel().view(float))[0]
        err=max(err,np.max(abs(np.array([gap,min(h[:10]),min(h),.5-e[-2],score])-r[5:])))
        values.append([gap,score,min(h)])
    assert err<1e-10
    print('agreement',err,'n',len(U))
    for label,b in [('all',np.arange(len(U))),('released',np.nonzero(A[:,1]==2)[0])]:
        i=b[A[b,5].argmin()]
        print(label,'min row',i,'gap',A[i,5],'direct',A[i,9],'min entropy',A[i,7],'near_zero',np.count_nonzero(abs(A[b,5])<=1e-10))
    for t in [.001,.02,.1,.2]:
        b=np.nonzero(A[:,7]>=t)[0]
        print('h>=',t,'n',len(b),'gap',A[b,5].min(),'row',b[A[b,5].argmin()])
    assert np.min(np.array(values)[:,:2])> -1.e-10
    print('NUMERICAL REPLAY PASS')
