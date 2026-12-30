"""Other split roots after a square-root coordinate change. Run inside checks/."""
import torsion35 as m
from itertools import combinations
from math import prod
from collections import Counter
K,B,w,a,k=m.K,m.B,m.b,m.a,m.k
forms=[(1,0),(0,1),(4-k,k),(k-2,k+2)]
names='IbFG'
def norm(f,p):
    p=B(p)
    d=f.degree()
    if p.degree()==0:return p[0]**d
    if p.degree()==1:return (-p[1])**d*f(-p[0]/p[1])
    assert p.degree()==2
    v=f%p
    return p[2]**d*(v[0]**2-v[0]*v[1]*p[1]/p[2]+v[1]**2*p[0]/p[2])
def branch(f,N,D):
    l=[norm(f,N-t*D)for t in m.roots]
    d=f.degree()
    c=norm(f,D)
    if not c or not all(l):return -1
    norms=[l[0]/c,k**d*l[1]/c,(k+2)**d*l[2]/c,k**d*prod(l[3:])/c**3]
    loc=set().union(*(m.odds(g)for g in norms))
    return sum(max(1,t.degree())for t in loc)
def chart(i,j):
    l0,l1=forms[i];p0,p1=forms[j]
    N,D=l0-p0*w*w,p1*w*w-l1
    ap=[a-2,a+2]
    h=[[K(1)]*3,[K(1),*ap],[K(2),a*a-2*a-1,a*a+2*a-1],[None,(a-1)**2,(a+1)**2]]
    z=[]
    for ix,r in enumerate(m.roots[3:]):
        if not h[i][ix] or not h[j][ix]:continue
        s=h[i][ix]/h[j][ix]
        assert s**2*(p0+p1*r)==l0+l1*r
        z.extend([s,-s])
    assert len(set(z))==len(z) and len(z) in (4,6)
    return z,N,D
def run():
    nonsym=0; relevant=0; lower=10000
    count=Counter()
    for j,i in combinations(range(4),2):
        z,N,D=chart(i,j)
        lab=names[i]+names[j]
        for ids in combinations(range(len(z)),4):
            group=[]
            formula=list(m.formulas(ids,z))
            new=len(set(i//2 for i in ids))==3
            nonsym+=int(new)
            for tag,h in formula:
                assert h
                fs=list(m.factors(h))
                assert prod(f**j for f,j in fs)==h.monic()
                for f,mul in fs:
                    q=branch(f,N,D)
                    if new:
                        assert q>4
                        relevant+=1;lower=min(q,lower)
                    group.append((tag,f.degree(),q,'new' if new else 'paired'))
                    count[(lab,q>4)]+=1
            for t in sorted(group):print(lab,''.join(map(str,ids)),*t,flush=True)
    print(sorted(count.items()))
    print(nonsym,relevant,lower)
    assert (nonsym,relevant,lower)==(36,370,8)
if __name__=='__main__':run()
