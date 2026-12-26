from endpoint import *
import sys,time,gzip,json,os
from flint import fmpz_mat as Z
from scipy.linalg import qr
if not __debug__:raise SystemExit('Do not use -O')
def inputs(path):
    h=words()
    with gzip.open(path,'rt') as fp:
        data=json.load(fp)
    assert len(data)==4
    for d,x in data:
        assert type(d) is int and d>0
        assert len(x)==len(h) and all(type(u) is int for u in x)
    return h,[(np.array(x,object),d) for d,x in data]
def indices(js,lookup):
    vs=np.array([v for v in it.product(*(range(sizes[j]) for j in js))
       if sum(not scalar[j][k] for j,k in zip(js,v)) in [1,2] and sum(odd[j][k] for j,k in zip(js,v))%2==0],np.int32)
    n=len(vs)
    ids=np.empty((n,n),np.int32)
    for i,x in enumerate(vs):
        for r in range(i+1):
            t=tuple(sorted(labels.index(t0) for t0 in zip(js,x,vs[r])))
            ids[i,r]=ids[r,i]=lookup[t]
    return vs,ids
def test(A):
    assert np.array_equal(A,A.T)
    if not len(A) or not np.any(A):return 0
    Y=np.asarray(A,float)
    assert min(A.diagonal())>=0
    sel=np.flatnonzero(Y.diagonal()>0)
    d=np.sqrt(Y.diagonal()[sel])
    V=Y[np.ix_(sel,sel)]/d[:,None]/d[None,:]
    u=qr(V,pivoting=True,mode='economic')[2]
    r=Z(A.tolist()).rank()
    idx=sel[u[:r]]
    B=A[np.ix_(idx,idx)]
    assert len(B)==r
    H=np.array(B,float)
    w=1/np.sqrt(np.diag(H))
    try:U=np.linalg.inv(np.linalg.cholesky(w[:,None]*H*w))*w
    except Exception:
        print('FAILED',A.shape,r,'num',sum(np.linalg.eigvalsh(V)>1e-10),'mineig',min(np.linalg.eigvalsh(V)));raise
    U=U/abs(U).max()
    T=Z([[round(float(u)*2**57) for u in row] for row in U])
    G=T*Z(B.tolist())*T.transpose()
    assert all(2*row[i]>sum(map(abs,row)) for i,row in enumerate(G.tolist()))
    return r
def pieces(A,V,pairs):
    if not pairs:
        yield A
        return
    a,b=pairs[0]
    vr=V.copy();vr[:,a],vr[:,b]=V[:,b],V[:,a]
    d={tuple(t):i for i,t in enumerate(V)}
    ix=np.array([d[tuple(t)] for t in vr],int)
    assert np.array_equal(ix[ix],np.arange(len(ix)))
    assert np.array_equal(A[ix,:],A[:,ix])
    for s in (1,-1):
        sel=np.flatnonzero(np.arange(len(ix))<=ix-(s<0))
        if len(sel):
            T=A[np.ix_(sel,sel)]+s*A[np.ix_(sel,ix[sel])]
            yield from pieces(T,V[sel],pairs[1:])
def prove(file):
    start=time.time()
    h,xs=inputs(file)
    lookup={tuple(w):i for i,w in enumerate(h)}
    lookup.update({tuple(sorted(tr[w])):i for i,w in enumerate(h)})
    physical=blocks=sectors=nonempty=total=maxn=0
    ranks=np.zeros(4,dtype=int)
    for js in it.combinations_with_replacement(range(3),5):
        sectors+=1
        vs,ids=indices(js,lookup)
        times=math.prod(2*j+2 for j in js)*120//math.prod(math.factorial(js.count(j)) for j in set(js))
        physical+=len(vs)*times
        if not len(vs):continue
        nonempty+=1
        pairs=[]
        for j in set(js):
            ix=[i for i,v in enumerate(js) if v==j]
            pairs.extend(list(zip(ix[::2],ix[1::2])))
        for k,(x,d) in enumerate(xs):
            sm=0
            for A in pieces(x[ids],vs,pairs):
                r=test(A)
                ranks[k]+=r*times;total+=1;sm+=len(A);maxn=max(maxn,len(A))
            assert sm==len(vs)
            blocks+=1
        print(js,len(vs),'total',total,'seconds',round(time.time()-start,2),flush=True)
    assert physical==105*528*32 and sectors==21 and blocks==4*nonempty
    print('PASS dimension',physical,'sectors',sectors,'nonempty',nonempty,'blocks',blocks,'pieces',total,'max',maxn,'ranks',ranks)
if __name__=='__main__':prove('certificate.json.gz')
