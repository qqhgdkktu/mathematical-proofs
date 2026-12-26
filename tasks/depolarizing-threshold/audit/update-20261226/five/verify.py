"""Integer proof for three input copies, five sites. Python 3.12 without -O."""
from core import *
from keys import keys
import subprocess as sub,ctypes as ct,tempfile
def log(*a):print(*a,flush=True)
BINO=np.array([[math.comb(k+j,j+1) for k in range(42)] for j in range(5)],np.int32)
def rank(a):
    s=0
    for j in range(5):s=s+BINO[j,a[...,j]]
    return s
@lru_cache(None)
def tables():
    words=np.asarray(list(it.combinations_with_replacement(range(42),5)),np.int32)
    assert np.array_equal(np.sort(rank(words)),np.arange(len(words)))
    lut=np.full(len(words),-1,dtype=np.int32)
    ok=np.ones(len(words),bool)
    for k in (1,2):
        a,b=[np.array([P[r[0]][r[k]] for r in labels])[words] for P in [scalar,odd]]
        ok &= (~a.all(axis=1))&(b.sum(axis=1)%2==0)
    words=words[ok]
    l=rank(words);r=rank(np.sort(tr[words],axis=1));mask=l<=r
    positions=np.arange(mask.sum())
    lut[l[mask]]=positions;lut[r[mask]]=positions
    assert np.array_equal(lut[l],lut[r]) and (lut[l]>=0).all()
    assert len(positions)==175590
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
def joint(q,line):
    assert len(line)==6 and min(line[2:])>-1
    V,d=localK(q)
    h=tables()[0]
    den=math.lcm(*(x.denominator for x in line))*20
    weights=[5-np.array([scalar[row[0]][row[j]] for row in labels],int)[h].sum(axis=1) for j in (1,2)]
    wt=np.full(len(h),den,object)
    for k,c in enumerate(line[2:],1):
        for v in weights:wt=wt+int(c*den/2)*(v==k).astype(object)
    prod=wt*exact(q)[0]
    for S,sgn in [(S12,1),(S23,-1)]:
        K,m=encode(rawB@S)
        tmp=np.zeros(len(h),object)
        for x,v in zip(V,FAC,strict=True):
            y=K@x
            for ids in (h,tr[h]):
                a,b,c=1,0,0
                for j in range(5):
                    X=x[ids[:,j]];Y=y[ids[:,j]]
                    a,b,c=a*X,b*X+a*Y,c*X+b*Y
                tmp=tmp+v*(int(line[0]*den/10)*b*m+int(line[1]*den/20)*c)
        if S is S12:p,D0=plus(prod,den*d**5,sgn*tmp,den*d**5*m*m)
        else:p,D0=plus(p,D0,sgn*tmp,den*d**5*m*m)
    return p,D0*U0
def operator_terms(q,line,identity=False):
    """The multiplier or its Hermitian product with K. Both are compressed on E.
    Slots 0,1 are the spin legs of W. Slot 2 is the active input, 3 and 4 are auxiliary.
    Each group of five numbers multiplies the right Pauli projector, weights 1 to 5.
    """
    assert len(line)==66+len(keys)
    h=tables()[0]
    if identity:
        M,d=encode(np.eye(32,dtype=int))
        V=M.T
        signs=(1,)
    else:
        V,d=localK(q)
        signs=FAC
    den=math.lcm(*(x.denominator for x in line))*20
    weights=np.array([not scalar[j][r] for j,_,r in labels],int)
    words=[h,tr[h]]
    pw=[weights[ind].sum(axis=1)-1 for ind in words]
    assert all(min(w)>=0 and max(w)<=4 for w in pw)
    beta=np.array([int(t*den/2) for t in line[2:6]]+[0],object)
    base=sum(v*tensor(x) for v,x in zip(signs,V))
    a=base*(den+beta[pw[0]]+beta[pw[1]])
    D=den*d**5
    k=6
    for legs,stop in [((0,3),5),((1,3),5),((3,4),2)]:
        mapping,m=encode(rawB@swap(*legs))
        parts=[]
        for r in range(1,stop+1):
            v=den//(2*math.comb(5,r))
            assert all((v*c).denominator==1 for c in line[k:k+5])
            parts.append(np.array([int(v*c) for c in line[k:k+5]],object))
            k+=5
        tmp=0
        for sign,x in zip(signs,V):
            y=mapping@x
            for ids,j in zip(words,pw):
                # Coefficients of the product of the five local pencils x+t*y/m.
                idx=np.flatnonzero(((x[ids]!=0)|(y[ids]!=0)).all(axis=1))
                # r sites exchanged, l of them in the support of the input word of W.
                arr={(0,0):1}
                for bit in range(5):
                    a0=x[ids[idx,bit]]
                    a1=y[ids[idx,bit]]
                    w=weights[ids[idx,bit]]
                    nxt={}
                    for (r,l),z in arr.items():
                        nxt[r,l]=nxt.get((r,l),0)+z*a0
                        if r<stop:
                            for occupied in (0,1):
                                pair=(r+1,l+occupied)
                                nxt[pair]=nxt.get(pair,0)+z*a1*(w==occupied)
                    arr=nxt
                term=np.zeros(len(ids),object)
                for (r,l),component in arr.items():
                    if r==0:continue
                    coeff=parts[r-1].copy()
                    for key,u in zip(keys,line[66:],strict=True):
                        if (legs,r,l)==(key[0],key[1],key[3]):
                            c=den*u/(2*math.comb(5,r))
                            assert c.denominator==1
                            coeff[key[2]-1]+=int(c)
                    term[idx]+=sign*component*coeff[j[idx]]*m**(stop-r)
                tmp=tmp+term
        a,D=plus(a,D,tmp,den*d**5*m**stop)
    assert k==66
    return a,D if identity else D*U0

def joined(q,line):
    a,d=operator_terms(q,line)
    corr,dc=joint(q,tuple(line[:2])+(F(0),)*4)
    orig,do=exact(q)
    return plus(a,d,*plus(corr,dc,-orig,do))

def multiplier(q,line):
    a,d=operator_terms(q,line,True)
    # Conjugate the three input transposes before compressing.
    # This preserves the set of tested product values via u -> J^5 conjugate(u).
    G,b=encode(spin(rawB,(2,3,4)))
    a,d=apply(G,a),d*b**5
    u,v=project(a)
    return plus(u,v*d,*complement())

def remainder(q,X,m,line,sector=0,floor=F(0)):
    assert sector==5 and floor==F(1,10**10)
    a,d=joined(q,line)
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
    ix.sort(axis=-1)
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
def prove(file):
    start=time.time()
    test_basis()
    proposal=json.loads(Path(file).read_text())
    assert F(proposal.pop('eta'))==ETA
    sector=proposal.pop('sector',0)
    floor=F(proposal.pop("floor",0))
    assert sector==5 and floor==F(1,10**10)
    assert sorted(proposal)==['D','Q','Z','den','line','q']
    q=F(proposal['q']);m=proposal['den']
    assert isinstance(m,int) and m>0 and F(0)<q<F(3,4)
    X=[]
    for name in 'QZD':
        x=proposal[name]
        assert len(x)==len(tables()[0]) and all(type(t) is int for t in x)
        X.append(np.array(x,object))
    log('q',q,'read',round(time.time()-start,2))
    line=tuple(map(F,proposal["line"]))
    log("stationarity terms",len(line),"sector",sector)
    t,dt=multiplier(q,line)
    assert dt>0
    log("multiplier SHA256",__import__("hashlib").sha256(json.dumps(t.tolist()).encode()).hexdigest())
    log("subtracted full norm coefficient",floor)
    p,d=remainder(q,X,m,line,sector,floor)
    import hashlib
    log("P exact SHA256",hashlib.sha256(json.dumps(p.tolist()).encode()).hexdigest())
    log('computed P',d.bit_length(),'bits',round(time.time()-start,2))
    total=num=maxn=0
    for js in it.combinations_with_replacement(range(3),5):
        vs,ids=layout(js)
        pairs=[]
        for j in set(js):
            ix=[i for i,v in enumerate(js) if v==j]
            pairs.extend(list(zip(ix[::2],ix[1::2])))
        for name,x in zip('BPQZD',[t,p]+X):
            sm=0
            for A in pieces(x[ids],vs,pairs):
                pd(A);total+=1;sm+=len(A);maxn=max(maxn,len(A))
            assert sm==len(vs);num+=1
        log(''.join(map(str,js)),len(vs),'ok',total,'sec',round(time.time()-start,2))
    assert num==105 and total==280 and d>0
    log('PASS',q,'blocks',num,'pieces',total,'max',maxn,'sec',round(time.time()-start,2))
if __name__=='__main__':prove(sys.argv[1])
