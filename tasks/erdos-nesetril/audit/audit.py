from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(HERE))
if not __debug__: raise RuntimeError("Run these extra tests without -O")
if len(sys.argv)!=2: raise SystemExit("Pass the upstream pair-bounds directory containing check_degree_six.py")
sys.path.append(sys.argv[1])
from verify_pairs import *
from check_degree_six import constraints, pair_types as original
from collections import Counter
from itertools import combinations_with_replacement

def audit(d,k,certs):
    C=2*d*(d-1)-k
    degrees=range(1,d+1)
    groups=list(combinations_with_replacement(degrees,2))
    fixed,auxiliary,eq=constraints(d,C)
    full=set(pair_types(d,C))
    canon={p for p in full if p[0]!=p[1] or p[4]<=p[5]}
    ref={(r,s,*p) for r,s in groups for p in original(r,s,d,C)}
    assert canon == ref
    for (r,s),cols in zip(groups,fixed[d:],strict=True):
        for v,(j,f,a,b,z,c) in zip(cols,original(r,s,d,C),strict=True):
            for i,l,h in [(r,s,a),(s,r,b)]:
                v['sum',i] += l
                v['hi',i] += 1
                v['lo',i] -= 1
                x=(i*j-f+h)*l
                v['extra',i] -= x
                v['top',i] += x
    for r in degrees:
        v=fixed[r-1][0]
        v['cost',r]=0
        v['lim',r]=-r*C
        aux=Counter({('top',r):-1,('cost',r):-2,('lim',r):1,'lmax':1})
        auxiliary.append(aux)
        eq.add(('sum',r))
    def vertices(n,m):
        for r in degrees:
            v=fixed[r-1][0].copy()
            v['extra',r]=r*(n-1)
            v['top',r]=-r*(n-1)
            v['sum',r]=r-2*n
            v['hi',r]=1-m
            v['lo',r]=m-1
            yield v
    def coeff(cert):
        price=Counter(lmax=cert['rate'])
        for r,row in enumerate(cert['rows'],1):
            for key,value in zip(('red','blue','a','b','z','common','sum'),row):
                price[key,r]=value
            price['hi',r]=max(row[7],0)
            price['lo',r]=max(-row[7],0)
            price['cost',r]=row[8]
            price['top',r]=max(row[9],0)
            price['extra',r]=max(-row[9],0)
            price['lim',r]=max(0,2*row[8]+max(0,row[9])-price['lmax'])
            for h,v in enumerate(row[10:]):price['cover',r,h]=v
        for r,s,h,v in cert['paths']:price['tangent',r,s,h]+=v
        for r in degrees:
            price['wedge',r]=max(sum(price['tangent',r,s,h] for h in range(1,s)) for s in degrees)
        assert all(type(v)==int and (key in eq or v>=0) for key,v in price.items())
        def dot(col): return sum(price[key]*v for key,v in col.items())
        assert min(map(dot,auxiliary))>=0
        pmin=min(dot(col) for group in fixed[d:] for col in group)
        def vert(n,m):return list(map(dot,vertices(n,m)))
        A=vert(0,0)
        B=[x-y for x,y in zip(vert(1,0),A)]
        E=[x-y for x,y in zip(vert(0,1),A)]
        mu,least,func=coefficients(d,C,cert)
        assert mu==price['lmax'] and pmin==least
        for n,m in [(0,0),(1,0),(0,1),(151,299)]:
            assert vert(n,m)==[func(r,n,m) for r in degrees]
        def ok(n,m,U):
            bound=price['lmax']*2*U
            lhs=comb(m,2)*pmin
            V=[A[i]+B[i]*n+E[i]*m for i in range(d)]
            return lhs+min(V)*m>bound or min((lhs-bound)*r+2*n*V[r-1] for r in degrees)>0
        return ok
    columns=[coeff(c) for c in certs]
    # Enumerate strict integer threshold tests by scanning. No floor/ceil routine.
    D=2*d*(d-1)
    # A=A6/6, B=B6/6, T=Tn/D.
    A6=6*(3*k//2-D)-2
    B6=3*d*d+12*d-6
    Tn=2*D+2*(k&1)
    assert B6>A6>0
    assert (D+1)*6*(B6-A6)*D >= B6*(B6+6*C)*D-Tn*A6*(A6+6*C)
    certset=set()
    for n in range(1,D+2):
        if 6*n*D<=A6*Tn:continue
        if n*6*(B6-A6)*D>=B6*(B6+6*C)*D-Tn*A6*(A6+6*C):continue
        U=-1
        while (U+1)*36*D < (A6+6*C)*(6*n*D-A6*Tn):U+=1
        for m in range(1,2*n+1):
            if m*d<2*n:continue
            certset.add((n,m,U))
    assert certset==set(cases(d,k))
    private=[None]*len(certs)
    for n,m,u in sorted(certset):
        hits=[i for i,f in enumerate(columns) if f(n,m,u)]
        assert hits
        if len(hits)==1:private[hits[0]]=(n,m)
    print(d,len(canon),len(full),len(certset),len(certs),private,flush=True)
if __name__=="__main__":
    data=list(map(json.loads,(HERE/'certificates.jsonl').read_text().splitlines()))
    for d,k in enumerate(PALETTES,7):audit(d,k,[c for c in data if c['d']==d])
