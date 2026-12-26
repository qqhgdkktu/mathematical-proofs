"""Interval lower eigenvalues and exact signatures. Input vectors are exact binary64 rays."""
from certify import mat,adj,acb_mat,arb,q,np
from purity import key,max_purity,Path,F,hashlib,json,sys
from interval_all import bound
import csv,math
if not __debug__:raise RuntimeError('Assertions required')
def digest(signature):
    return hashlib.sha256(','.join(map(str,signature)).encode()).hexdigest()
def prior(path):
    d=json.loads((path/'reference-purities.json').read_text())
    refs=[tuple(map(F,a)) for vals in d['arrays'].values() for a in vals]
    refs.extend(map(key,np.load(path/'double.npz',allow_pickle=False)['U'].reshape(-1,64)))
    assert len(refs)==750
    return ''.join(k+'\n' for k in sorted(map(digest,refs)))
def rho(x):
    u=mat(x[:,None]);a=u*adj(u)/(adj(u)*u)[0,0].real
    h=2*q/3;k=1-h;t=1-2*h
    for bit in (1,2,4,8,16,32):
        for i in range(64):
            if i&bit:continue
            for j in range(64):
                if j&bit:continue
                a0,a1=a[i,j],a[i+bit,j+bit]
                a[i,j]=k*a0+h*a1;a[i+bit,j+bit]=h*a0+k*a1
                a[i+bit,j]*=t;a[i,j+bit]*=t
    return a
def certify_minrho(x,lower):
    R=rho(x)
    H=R-mat(np.eye(64))*arb(lower)
    L=np.linalg.cholesky(np.array(H.tolist(),complex))
    B=mat(np.linalg.inv(L));G=B*H*adj(B)
    assert min(G[i,i].real-sum(abs(G[i,j]) for j in range(64) if j!=i) for i in range(64))>0
def analyze():
    data=np.load('barrier.npz',allow_pickle=False)
    assert data['U'].shape==(48,2,64)
    old=Path('prior-sha256.txt').read_text()
    if sys.argv[1:]:assert prior(Path(sys.argv[1]))==old
    old=old.splitlines()
    assert len(old)==750
    keys=set()
    minD=['.1028','.311','.4746']
    delta=['.000134','.001','.001445']
    regular=['.00000238','.0000178','.0000257']
    large=['.00000586','.0000437','.0000632']
    hq=2*F('.22139222157712458061741315580171')/3
    assert (1-hq)<F('.853') and 1-2*hq<F('.705')
    c=F('.853')**3+((1+F('.705')**2)/2)**3
    table=[]
    for i,(u,v) in enumerate(data['U']):
        j=i%3
        rad,m=(large,'.002074') if (i//3)%4==1 and i!=27 else (regular,'.000344')
        for x in (u,v):
            k=digest(key(x))
            assert k not in keys and k not in old
            keys.add(k)
        assert F(bound(i,0))==F('.5')-F(delta[j])
        assert (F(rad[j])*c)**2<F(m)*F(delta[j])**2
        purD='.564' if rad==large else minD[j]
        purity=max_purity(u)
        assert purity<1-F(('.021','.18','.38')[j])
        assert purity<(1-F(purD)**2/2)**4
        certify_minrho(u,m)
        table.append([i,delta[j],m,rad[j],purD,str(purity)])
        print(i,delta[j],m,rad[j],purD,float(purity),flush=True)
    print('PASS 48 density lower bounds, rational radii and 31 cuts, 96 signatures vs 750')
    return table
if __name__=='__main__':
    rows=analyze()
    with Path('centers.csv').open() as fp:
        assert list(csv.reader(fp))[1:]==[list(map(str,r)) for r in rows]
    print('PASS centers.csv')
