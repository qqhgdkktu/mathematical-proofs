"""Full unsplit multiplicities, integral subspaces with positive Gram matrix."""
from endpoint import *
from flint import fmpz_mat
import gzip,json,time
if not __debug__:raise RuntimeError('Assertions required')
def inertia(X):
    n=len(X)
    assert np.array_equal(X,X.T)
    A=fmpz_mat(X.tolist())
    rank=A.rank()
    if not rank: return 0
    Y=np.asarray(X,float)
    e,U=np.linalg.eigh(Y/np.max(abs(Y)))
    V=fmpz_mat(np.rint((2.**48)*U[:,-rank:].T).astype(np.int64).tolist())
    W=V*A*V.transpose()
    assert all(2*row[j]>sum(map(abs,row)) for j,row in enumerate(W.tolist()))
    return rank
def test(path):
    start=time.time()
    with gzip.open(path,'rt') as fp:
        data=json.load(fp)
    h=words()
    lookup={min(tuple(x),tuple(sorted(tr[x]))):j for j,x in enumerate(h)}
    counts=[0,0,0,0]; dim=0
    for js in it.combinations_with_replacement(range(3),5):
        sets=[list(range(len(high[j]))) for j in js]
        I0=[(np.stack(g)@swap(0,1)*np.stack(g)).sum(axis=1)>0 for g in high]
        I1=[(np.stack(g)@swap(3,4)*np.stack(g)).sum(axis=1)<0 for g in high]
        rows=[x for x in it.product(*sets)
              if sum(I0[j][a] for j,a in zip(js,x)) in (1,2) and sum(I1[j][a] for j,a in zip(js,x))%2==0]
        if not rows:continue
        L={a:j for j,a in enumerate(labels)}
        def entry(a,b):return tuple(sorted(L[t] for t in zip(js,a,b)))
        ids=np.array([[lookup[min(entry(x,y),entry(y,x))] for y in rows] for x in rows])
        mult=len(set(it.permutations(js)))*math.prod(2*j+2 for j in js)
        dim+=len(rows)*mult
        for i,(d,A) in enumerate(data):
            assert d>0
            counts[i]+=mult*inertia(np.array(A,object)[ids])
        print(js,len(rows),round(time.time()-start,2),flush=True)
    assert dim==1774080
    assert counts==[406560,392640,856320,743680]
    print('PASS unsplit dimension',dim,'ranks',counts)
if __name__=='__main__':test('certificate.json.gz')
