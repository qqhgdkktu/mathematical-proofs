"""Exact one-site purity signatures of the saved six-site rays (binary64 inputs).

The sorted signatures are necessary invariants of LU + site permutations.
Different signatures can also just reflect small numerical perturbations.
"""
from pathlib import Path
import numpy as np
from fractions import Fraction as F
import hashlib, json, sys

if not __debug__: raise RuntimeError("Enable assertions")
base=Path(__file__).resolve().parent
cache=base/'reference-purities.json'

def integers(x):
    assert x.dtype==np.complex128 and x.shape==(64,) and np.all(np.isfinite(x))
    parts=[v.as_integer_ratio() for v in x.copy().view(np.float64)]
    d=max(y for _,y in parts)
    a=[int(num)*(d//int(k)) for num,k in parts]
    r,s=a[::2],a[1::2]
    n=sum(v*v for v in a)
    assert n>0
    return r,s,n

def key(x):
    r,s,n=integers(x)
    out=[]
    for i in range(6):
        b=1<<i
        inds=[j for j in range(64) if not j&b]
        aa=sum(r[j]**2+s[j]**2 for j in inds)
        re=sum(r[j]*r[j+b]+s[j]*s[j+b] for j in inds)
        im=sum(s[j]*r[j+b]-r[j]*s[j+b] for j in inds)
        p=F(aa**2+(n-aa)**2+2*(re**2+im**2),n*n)
        assert F(1,2)<=p<=1
        out.append(p)
    return tuple(sorted(out))

def reference(dir):
    data={'arrays':{},'files':{}}
    for name in ['rays.npz','lifts.npz']:
        path=dir/name
        u=np.load(path,allow_pickle=False)['u'].reshape(-1,64)
        data['files'][name]=hashlib.sha256(path.read_bytes()).hexdigest()
        data['arrays'][name]=[list(map(str,key(x))) for x in u]
    assert [len(v) for v in data['arrays'].values()]==[288,126]
    return data

def max_purity(x):
    # All unordered nontrivial cuts are represented by subsets of the low five bits.
    r,s,n=integers(x)
    best=0
    for A in range(1,32):
        if A.bit_count()>3:A^=63
        row=[j for j in range(64) if j&A==j]
        col=[j for j in range(64) if j&A==0]
        assert len(row)*len(col)==64
        tr2=0
        for i in row:
            for j in row:
                if i<j:continue
                re=sum(r[i|b]*r[j|b]+s[i|b]*s[j|b] for b in col)
                im=sum(s[i|b]*r[j|b]-r[i|b]*s[j|b] for b in col)
                tr2+=(1 if i==j else 2)*(re**2+im**2)
        assert 0<tr2<=n**2
        best=max(best,tr2)
    return F(best,n*n)

def run():
    data=json.loads(cache.read_text())
    if sys.argv[1:]:
        assert reference(Path(sys.argv[1]))==data
        print('PASS signatures rebuilt from the prior two archives',data['files'])
    prior=[tuple(map(F,a)) for vals in data['arrays'].values() for a in vals]
    curr=np.load(base/'tilted.npz',allow_pickle=False)['U'].reshape(-1,64)
    new=list(map(key,curr))
    assert len(prior)==414 and len(new)==144
    assert len(set(new))==144 and not set(prior).intersection(new)
    # Exact control examples: product and GHZ, scalar, site permutation, local rotation.
    e=np.eye(64,dtype=np.complex128)
    assert key(e[0])==(1,)*6 and key(e[0]+e[63])==(F(1,2),)*6
    h=curr[0].reshape((2,)*6).swapaxes(0,4).reshape(2,32)
    assert key(2j*np.stack([h[1],-h[0]]).ravel())==new[0]
    def distance(x,y):
        return max(abs(a-b) for a,b in zip(x,y,strict=True))/2
    lower=[min(distance(x,y) for y in prior) for x in new]
    assert sum(a>F('.01') for a in lower)==103
    for label,seq in [('tilted',lower[::2]),('released',lower[1::2]),('combined',lower)]:
        print(label,'minimum lower bound',float(min(seq)),'maximum',float(max(seq)))
        for eps in ['0','1e-6','1e-4','1e-3','1e-2','5e-2']:
            print(label,eps,sum(z>F(eps) for z in seq))
    for eps in ['1e-4','1e-3','1e-2','5e-2']:
        ids=[]
        for i in sorted(range(len(new)),key=lambda i:-lower[i]):
            if lower[i]>F(eps) and all(distance(new[i],new[j])>F(eps) for j in ids):
                ids.append(i)
        if eps=='1e-2':assert len(ids)==56
        print('separated from prior and each other',eps,len(ids),ids)
    assert max_purity(e[0])==1 and max_purity(e[0]+e[63])==F(1,2)
    pur=[max_purity(v) for v in curr]
    assert max(pur)<1
    # Bind splits to the same decision as the interval verifier.
    gaps=np.load(base/'tilted.npz')['rows'][:,3:5].ravel()
    close=[i for i,g in enumerate(gaps) if g<=1.01e-5]
    assert len(close)==39
    for cutoff in ('0.001','0.01','0.1','0.25','0.5'):
        c=1-F(cutoff)**2/2
        far=[i for i,x in enumerate(pur) if x<c**4]
        near=[i for i in close if pur[i]>c**2]
        if cutoff=='0.01':assert len(near)==39
        if cutoff=='0.1':
            assert len(far)==50 and not set(far).intersection(close)
            assert sum(lower[i]>F('.01') for i in far)==36
        print('distance',cutoff,'far',len(far),'also LU distinct by .01',sum(lower[i]>F('.01') for i in far),
              'tight cases in far',len(set(close)&set(far)),'tight cases near product',len(near))
    print("PASS 144 exact distinct signatures versus 414 prior records")
if __name__=='__main__':run()
