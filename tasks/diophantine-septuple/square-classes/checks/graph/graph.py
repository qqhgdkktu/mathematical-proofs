"""Finite extension graph on an explicit signed pool. Bitsets are only filters."""
from itertools import combinations as choose
from collections import Counter
from math import prod
from controls import adj,canon,bad,Q

def r5(row):
    e=[sum(map(prod,choose(row,i))) for i in range(6)]
    return (e[5]-e[1])**2-4*(e[4]+e[2]+1)
def residue(v,p):
    d=v.denominator%p
    return (v.numerator%p)*pow(d,-1,p)%p if d else p

def scan(rows,extra,bank,generated):
    row=rows['AS-100']
    edges=[(i+1,j+1) for i,j in choose(range(7),2)
           if r5([x for k,x in enumerate(row) if k not in (i,j)])==0]
    assert len(edges)==4
    print('AS-100 R5 complement edges',edges)
    known=set(map(canon, list(rows.values())+list(extra.values())))
    base=set()
    for r in known:
        [(f,g)]=bad(r)
        base.update(map(canon,choose([v for v in r if v not in (f,g)],4)))
    orig={abs(x) for r in bank|known for x in r}
    pool=[v for x in sorted(orig|generated) for v in (x,-x)]
    print('bases',len(base),'original absolute values',len(orig),'sum absolute values',len(generated),'total signed',len(pool))
    tests=[]
    for p in (13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83):
        classes=[bytearray((len(pool)+7)//8) for i in range(p+1)]
        for i,v in enumerate(pool):
            classes[residue(v,p)][i//8]|=1<<(i%8)
        masks=[int.from_bytes(b,'little') for b in classes]
        squares={i*i%p for i in range(p)}
        ok=[sum(masks[j] for j in range(p+1) if j==p or (1+i*j)%p in squares) for i in range(p)]
        tests.append((p,ok))
    hist=Counter()
    hits=Counter()
    passed=0
    wedges=set()
    triangles=set()
    extra5=set()
    for q in sorted(base):
        mask=(1<<len(pool))-1
        for p,ok in tests:
            for a in q:
                r=residue(a,p)
                if r!=p:mask&=ok[r]
        common=[]
        while mask:
            l=mask&(-mask)
            v=pool[l.bit_length()-1]
            mask^=l
            passed+=1
            if v not in q and all(adj(a,v) for a in q):
                common.append(v)
                if abs(v) not in orig:extra5.add(canon((*q,v)))
        assert len(common)>=3
        hist[len(common)]+=1
        for t in choose(common,3):
            n=sum(adj(a,b) for a,b in choose(t,2))
            hits[n]+=1
            if n==2:wedges.add(canon(q+t))
            if n==3:triangles.add(canon(q+t))
    assert known<=wedges
    print('surviving modular filters',passed,'histogram of common neighbors',hist,'new quintuple sets using sum-only value',len(extra5))
    print('triple counts by edge number',hits,'20/21 sets',len(wedges),'outside known',len(wedges-known),'21/21',len(triangles))
    for v in sorted((wedges-known)|triangles): print('additional set',*map(str,v))
    assert len(base)==678 and len(pool)==252612
    assert hist=={3:3,4:309,5:358,6:8} and len(extra5)==1047
    assert hits=={0:2198,1:2101,2:680} and wedges==known and not triangles

    from pathlib import Path
    with Path('extra5.tsv').open('w') as f:
        for t in sorted(extra5):
            print(*t,sep='\t',file=f)
