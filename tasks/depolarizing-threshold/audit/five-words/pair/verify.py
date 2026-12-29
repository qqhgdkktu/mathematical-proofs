"""Integer proof for three input copies, five sites. Python 3.12 without -O."""
from core import *
import gzip
import subprocess as sub,ctypes as ct,tempfile
def log(*a):print(*a,flush=True)
BINO=np.array([[math.comb(k+j,j+1) for k in range(42)] for j in range(5)],np.int32)
BINO[3:]=BINO[:2]*math.comb(44,3)
def ordered(a):
    b=a.copy()
    b[...,:3].sort(axis=-1); b[...,3:].sort(axis=-1)
    return b
def rank(a):
    s=0
    for j in range(5):s=s+BINO[j,a[...,j]]
    return s
@lru_cache(None)
def tables():
    first=np.array(list(it.combinations_with_replacement(range(42),3)),np.int32)
    end=np.array(list(it.combinations_with_replacement(range(42),2)),np.int32)
    words=np.column_stack([np.tile(first,(len(end),1)),np.repeat(end,len(first),axis=0)])
    assert np.array_equal(np.sort(rank(words)),np.arange(len(words)))
    lut=np.full(len(words),-1,dtype=np.int32)
    ok=np.ones(len(words),bool)
    for k in (1,2):
        a,b=[np.array([P[r[0]][r[k]] for r in labels])[words] for P in [scalar,odd]]
        ok &= (~a.all(axis=1))&(b.sum(axis=1)%2==0)
    words=words[ok]
    l=rank(words);r=rank(ordered(tr[words]));mask=l<=r
    positions=np.arange(mask.sum())
    lut[l[mask]]=positions;lut[r[mask]]=positions
    assert np.array_equal(lut[l],lut[r]) and (lut[l]>=0).all()
    assert len(positions)==1510028
    return words[mask].copy(),lut
@lru_cache(None)
def kernel():
    with tempfile.TemporaryDirectory() as t:
        exe=Path(t)/'power.so'
        sub.run(['c++','-std=c++17','-O3','-fPIC','-shared',str(base/'integer.cpp'),'-o',str(exe)],check=True)
        f=ct.CDLL(str(exe)).power
        p=ct.c_void_p
        f.argtypes=[p,p,ct.c_int,p,p,p,ct.c_int,p]
        f.restype=ct.c_int
        return f
def apply(G,x):
    # Evaluate each output in the unnormalized local basis.
    h,lut=tables()
    assert G.shape==(42,42)
    assert all(type(u) is int for u in G.ravel())
    m=max(sum(map(abs,row)) for row in G)
    assert m<2**62 and max(1,m)**5 * (2**29-1)<2**127
    G=np.array(G,dtype=np.int64,order='C')
    n=len(x);k=max(1,(max(map(abs,x)).bit_length()+28)//29)
    y=abs(x);digits=np.empty((n,k),np.int32)
    for j in range(k):
        digits[:,j]=y%(1<<29)
        y=y//(1<<29)
    assert not y.any()
    digits[x<0]*=-1
    result=np.empty((n,k,2),np.uint64)
    def ptr(t):
        assert t.flags.c_contiguous
        return ct.c_void_p(t.ctypes.data)
    assert kernel()(ptr(G),ptr(h),n,ptr(lut),ptr(BINO),ptr(digits),k,ptr(result))==0
    z=0
    for j in range(k-1,-1,-1):
        col=result[:,j]
        z=z*(1<<29)+col[:,0].astype(object)+col[:,1].view(np.int64).astype(object)*(1<<64)
    return z
def project(a):
    # E on both sides is implicit in the lookup table.
    H=[encode(m) for m in (S12@rawB,rawB@S12,S12@rawB@S12)]
    s=math.lcm(*(d for _,d in H))**5
    b=a*s
    for (G,d),w in zip(H,[2,2,4]):b+=apply(G,a)*(w*(s//d**5))
    return b,9*s
def tensor(x):
    return np.prod(x[tables()[0]],axis=1)
def exact(q):
    blocks,d=localK(q)
    return sum(c*tensor(x) for c,x in zip(FAC,blocks,strict=True)),U0*d**5
def complement():
    R,d=encode(np.stack([np.eye(32,dtype=int),S12]));a,b=R.T
    return 2*(tensor(a)-tensor(b)),3*d**5
def plus(a,d,b,e):
    c=math.gcd(d,e)
    return a*(e//c)+b*(d//c),d*(e//c)
def coefficient(q,order):
    # Row and rotated column, followed by three copies of the input.
    Id=np.eye(32,dtype=int)
    P=Id-swap(0,1)
    Q=Id+swap(0,1)
    T=Id-swap(0,2)-swap(1,2)
    R=2*swap(3,4)-Id
    assert np.array_equal(T@Q,2*T) and not (T@P).any()
    d=math.lcm(*(x.denominator for x in order))
    W=sum(int(w*d)*(Q@M) for w,M in zip(order[:3],[Id,T,T@R],strict=True))
    special=int(order[3]*d)*Q
    assert np.array_equal(W,W.T)
    A,b=encode(np.stack([P,W,special]))
    h=tables()[0]
    # Extract the term linear in z in the tensor product of P + z W.
    out=0
    prod=1
    for j in range(5):
        a,v=A[h[:,j]][:,[0,1 if j<3 else 2]].T
        out=out*a+prod*v
        prod=prod*a
    return out, d*(2*b)**5

def remainder(q,X,m,order,lam,floor):
    a,d=exact(q)
    u,v=coefficient(q,order)
    a,d=plus(a,d,lam.numerator*u,lam.denominator*v)
    I0,d0=encode(np.eye(32,dtype=int))
    a,d=plus(a,d,-floor.numerator*tensor(I0[:,0]),floor.denominator*d0**5)
    for x,bits in zip(X,[(2,3,4),(2,),(3,4)],strict=True):
        G,b=encode(spin(rawB,bits))
        a,d=plus(a,d,-apply(G,x),m*b**5)
        log('transposed',bits,'denominator bits',d.bit_length())
    u,v=project(a)
    return plus(u,v*d,*complement())
def layout(js):
    vs=np.array([v for v in it.product(*(range(sizes[j]) for j in js))
       if not all(scalar[j][k] for j,k in zip(js,v)) and sum(odd[j][k] for j,k in zip(js,v))%2==0],np.int32)
    ix=np.empty((len(vs),len(vs),5),dtype=np.int8)
    for a,j in enumerate(js):
        ix[:,:,a]=labels.index((j,0,0))+vs[:,a,None]*sizes[j]+vs[None,:,a]
    ix[:,:,:3].sort(axis=-1);ix[:,:,3:].sort(axis=-1)
    ids=tables()[1][rank(ix)]
    assert ids.min()>=0 and np.array_equal(ids,ids.T)
    return vs,ids
def pd(A):
    assert np.array_equal(A,A.T)
    if not len(A):return
    if len(A)==1:
        assert A[0,0]>0
        return
    Y=np.asarray(A,float)
    assert min(Y.diagonal())>0
    d=1/np.sqrt(np.diag(Y))
    U=np.linalg.inv(np.linalg.cholesky(d[:,None]*Y*d))*d
    U=U/abs(U).max()
    T=Z([[round(float(u)*2**57) for u in row] for row in U])
    G=T*Z(A.tolist())*T.transpose()
    assert all(2*row[i]>sum(map(abs,row)) for i,row in enumerate(G.tolist()))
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
def data(file):
    with gzip.open(file,'rt') as fp:
        proposal=json.load(fp)
    assert sorted(proposal)==['D','Q','Z','den','floor','lam','order','q']
    q=F(proposal['q'])
    assert q==F('0.2213922215771')
    order=tuple(map(F,proposal['order']))
    lam=F(proposal['lam'])
    floor=F(proposal['floor'])
    assert len(order)==4 and floor>0 and lam>0
    m=proposal['den']
    assert m==2**110
    X=[]
    for name in 'QZD':
        x=proposal[name]
        assert len(x)==len(tables()[0]) and all(type(t) is int for t in x)
        X.append(np.array(x,object))
    return q,X,m,order,lam,floor

def prove(file):
    start=time.time()
    test_basis()
    q,X,m,order,lam,floor=data(file)
    log('q',q,'order',order,'factor',lam,'floor',floor)
    p,d=remainder(q,X,m,order,lam,floor)
    import hashlib
    log("P exact SHA256",hashlib.sha256(json.dumps(p.tolist()).encode()).hexdigest())
    log('computed P',d.bit_length(),'bits',round(time.time()-start,2))
    total=num=maxn=0
    for js in (v+i for v in it.combinations_with_replacement(range(3),3) for i in it.combinations_with_replacement(range(3),2)):
        vs,ids=layout(js)
        pairs=[]
        for j in set(js):
            ix=[i for i,v in enumerate(js[:3]) if v==j]
            pairs.extend(list(zip(ix[::2],ix[1::2])))
        if js[3]==js[4]:pairs.append((3,4))
        for name,x in zip('PQZD',[p]+X,strict=True):
            sm=0
            for A in pieces(x[ids],vs,pairs):
                pd(A);total+=1;sm+=len(A);maxn=max(maxn,len(A))
            assert sm==len(vs);num+=1
        log(''.join(map(str,js)),len(vs),'ok',total,'sec',round(time.time()-start,2))
    assert num==240 and total>=240 and d>0
    log('PASS',q,'blocks',num,'pieces',total,'max',maxn,'sec',round(time.time()-start,2))
if __name__=='__main__':prove(sys.argv[1])
