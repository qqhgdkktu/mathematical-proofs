"""Exact local graph search over common triples of sextuples. Requires gmpy2."""
import csv, sys, hashlib, collections
from itertools import combinations as choose, combinations_with_replacement as multic,product
from gmpy2 import mpq as Q, is_square, isqrt
from pathlib import Path
from math import comb

def sq(q):
    return is_square(q.numerator) and is_square(q.denominator)
def sqrt(q):
    assert sq(q)
    return Q(isqrt(q.numerator),isqrt(q.denominator))

def signature(xs):
    xs=tuple(sorted(xs))
    return min(xs, tuple(-x for x in xs[::-1]))

def read(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest()=="d10995b7a9c7158d4530970ab25bce1da10957dc8c75fff2da132891b2ac6496"
    known=set()
    bank=collections.defaultdict(set)
    with path.open() as f:
        for i,row in enumerate(csv.DictReader(f)):
            t=tuple(map(Q,row["entries"].split()))
            assert tuple(sorted(t))==t and len(set(t))==6 and all(t)
            assert all(sq(1+a*b) for a,b in choose(t,2))
            assert row["id"]==f"S{i:04}"
            known.add(signature(t))
            for base in choose(t,3):
                c=signature(base)
                bank[c].update(z if c==base else -z for z in t if z not in base)
    assert len(known)==4388
    return bank,known

def generate(base, ext, shift, radius):
    a,b,c=base
    r,s,t=a*b,a*c,b*c
    A=r+s+t
    B=r*s+r*t+s*t
    k=a*b*c
    def point(z):
        u=k*z
        return u, sqrt((u+r)*(u+s)*(u+t))
    def neg(X):
        return None if X is None else (X[0],-X[1])
    def add(X,Y):
        if X is None:return Y
        if Y is None:return X
        x,y=X
        u,v=Y
        if x==u and y==-v:return None
        h=(3*x*x+2*A*x+B)/(2*y) if x==u else (y-v)/(x-u)
        w=h*h-A-x-u
        return w,h*(x-w)-y
    S=(Q(1),sqrt((1+r)*(1+s)*(1+t)))
    P=[point(z) for z in [Q(0)]+sorted(ext)]
    assert len({x for x,y in P})==len(P)
    def translated(U,D):
        new=set()
        for v in U:
            for d in D:
                W=add(v,d)
                new.add(None if W is None else (W[0],abs(W[1])))
        return new
    steps=P+[neg(u) for u in P]
    U=set(P)
    for i in range(radius-1):
        U=translated(U,steps)
    initial=len(U)
    for n in range(shift):
        for pt in list(U):
            for d in (S,neg(S)):
                W=add(pt,d)
                U.add(None if W is None else (W[0],abs(W[1])))
    result={pt[0]/k for pt in U if pt is not None}
    result.difference_update((*base,Q(0)))
    assert result>=ext
    assert all(sq(1+z*x) for z in result for x in base)
    return sorted(result),initial

if __name__=='__main__' and sys.argv[1]=='pilot':
    bank,known=read(Path(sys.argv[2]))
    for b in sorted(bank,key=lambda x:-len(bank[x]))[:20]:
        v,h=generate(b,bank[b],2,5)
        print(*b,len(bank[b]),h,len(v),flush=True)

def graph(V):
    n=len(V)
    adj=[set() for _ in V]
    mask=[(1<<j)-1 for j in range(n)]
    nd=[(x.numerator,x.denominator) for x in V]
    if n>=65:
        for p in (43,47,53,59,61,67,71,73,79,83,89,97,101,103,107):
            rho=[int(a%p)*pow(int(b%p),-1,p)%p if b%p else p for a,b in nd]
            bucket=[0]*(p+1)
            for i,r in enumerate(rho):bucket[r]|=1<<i
            roots={i*i%p for i in range(p)}
            ok=[(1<<n)-1]*(p+1)
            groups=[(r,b) for r,b in enumerate(bucket[:-1]) if b]
            for r,_ in groups:
                ok[r]=bucket[p]+sum(m for s,m in groups if (1+r*s)%p in roots)
            for i,r in enumerate(rho):mask[i]&=ok[r]
    checks=0
    for i,m in enumerate(mask):
        a,b=nd[i]
        while m:
            j=m.bit_length()-1
            c,d=nd[j]
            checks+=1
            den=b*d
            if is_square((den+a*c)*den):
                adj[i].add(j)
                adj[j].add(i)
            m^=1<<j
    return adj,checks

def line(t):
    return " ".join(map(str,t))

def work(path,radius,shift,lo,hi):
    assert __debug__ and radius%2==1 and shift>=0
    bank,known=read(path)
    print("radius",radius,"shift",shift,"extensions",lo,hi, "triple bank",len(bank))
    counts=collections.Counter()
    allsix=set()
    all7=set()
    near=set()
    for b in sorted(bank,key=lambda x:(-len(bank[x]),x)):
        ext=bank[b]
        if not lo<=len(ext)<=hi:continue
        v,initial=generate(b,ext,shift,radius)
        G,checks=graph(v)
        counts.update(bases=1, initial=initial, nodes=len(v), pairs=comb(len(v),2), exact=checks, edges=sum(map(len,G))//2)
        counts['max_nodes']=max(counts['max_nodes'],len(v))
        represented=set()
        for i,E in enumerate(G):
            for j in E:
                if i>=j:continue
                common=E&G[j]
                for k in common:
                    if j>=k:continue
                    t=signature((*b,v[i],v[j],v[k]))
                    represented.update((v[i],v[j],v[k]))
                    counts['triangles']+=1
                    if t not in allsix:
                        assert len(set(t))==6 and all(t) and all(sq(1+x*y) for x,y in choose(t,2))
                        allsix.add(t)
                        if t not in known:print("outside",line(t),flush=True)
                for k,l in choose(sorted(common),2):
                    t=signature((*b,v[i],v[j],v[k],v[l]))
                    success=k in G[l]
                    D=all7 if success else near
                    if t not in D:
                        assert len(set(t))==7 and all(t)
                        assert sum(sq(1+x*y) for x,y in choose(t,2))==20+int(success)
                        D.add(t)
                        print("SEVEN" if success else "near",line(t),flush=True)
        assert represented>=ext
        counts["new_triangle_nodes"]+=len(represented-ext)
        if counts['bases']%50==0:print("progress",dict(counts),flush=True)
    print("summary",dict(counts))
    print("distinct",len(allsix),"outside",len(allsix-known),"near",len(near),"seven",len(all7))
if __name__=="__main__" and sys.argv[1]!="pilot":
    work(Path(sys.argv[1]),*map(int,sys.argv[2:]))
