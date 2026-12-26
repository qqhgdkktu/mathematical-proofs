"""Certify a principal subspace without restricting the five-qubit input."""
from verify import *
import verify, alternate, hashlib

def degree(path,second):
    test_basis()
    with gzip.open(path,'rt') as fp:
        a=json.load(fp)
    assert sorted(a)==['D','Q','Z','den','floor','q','weights']
    q,m,b=F(a['q']),a['den'],F(a['floor'])
    assert q in [F('.21967'),F('.21966992')] and m==2**110
    assert a['weights']==[1,2] and b==(F('1e-8') if q==F('.21967') else F('1e-10'))
    X=[]
    for name in 'QZD':
        arr=a[name]
        assert len(arr)==len(tables()[0]) and all(type(t) is int for t in arr)
        X.append(np.array(arr,object))
    if second:
        alternate.start=time.time()
        alternate.local_paulis(q)
        alternate.mutations()
        verify.apply=alternate.audited
    p,d=remainder(q,X,m,1,F(0),b)
    assert d>0
    log('P exact SHA256',hashlib.sha256(json.dumps(p.tolist()).encode()).hexdigest())
    # Since the restriction acts only on W, it commutes with the three
    # input transpositions, all replica projections and site permutations.
    physical=blocks=sectors=nonempty=total=maxn=0
    for js in it.combinations_with_replacement(range(3),5):
        sectors+=1
        vs,ids=layout(js)
        mask=np.array([sum(not scalar[j][i] for j,i in zip(js,row))<=2 for row in vs],bool)
        if second:
            swap01=swap(0,1)
            trip=[[int(h@swap01@h>0) for h in hs] for hs in high]
            assert np.array_equal(mask,[sum(trip[j][i] for j,i in zip(js,row)) in (1,2) for row in vs])
        vs=vs[mask];ids=ids[np.ix_(mask,mask)]
        physical+=len(vs)*math.prod(2*j+2 for j in js)*120//math.prod(math.factorial(js.count(j)) for j in set(js))
        if not len(vs):continue
        nonempty+=1
        pairs=[]
        for j in set(js):
            ix=[i for i,v in enumerate(js) if v==j]
            pairs.extend(list(zip(ix[::2],ix[1::2])))
        for x in [p]+X:
            sm=0
            for A in pieces(x[ids],vs,pairs):
                pd(A);total+=1;sm+=len(A);maxn=max(maxn,len(A))
            assert sm==len(vs)
            blocks+=1
    assert physical==105*528*32 and sectors==21 and blocks==4*nonempty
    log('PASS degree 1,2 q',q,'floor',b,'dimension',physical,'sectors',sectors,'nonempty',nonempty,'blocks',blocks,'pieces',total,'max',maxn)
if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--file',type=Path,default=base/'degree.json.gz')
    parser.add_argument('--alternate',action='store_true')
    args=parser.parse_args()
    degree(args.file,args.alternate)
