"""Selmer comparison for all primitive triples up to a hypotenuse bound."""
from descent import data, factors, val, basis_for, models, equations, rank, gcd, at2, bits
from collections import Counter
import csv,sys
from math import isqrt

def kernel(rows,n):
    piv={}
    for v in rows:
        while v:
            a=v.bit_length()-1
            if a not in piv:
                piv[a]=v
                break
            v^=piv[a]
    for i in range(n):
        if i not in piv:
            x=1<<i
            for j in sorted(piv):
                if (x&piv[j]).bit_count()%2:x|=1<<j
            yield x

def alternating(b,roots,W,delta):
    # Relax exactly the altered conditions. At w, a must be a unit class.
    size=len(b)
    # The second class may carry primes from W, so compute the unchanged
    # local tests on the full basis and discard rows at W explicitly.
    rows=list(equations(roots,b))
    # Real condition, 7 dyadic annihilators, then two rows per bad odd prime.
    assert len(rows)==8+2*(size-2)
    restricted=rows[:1]
    units=[at2(t) for t in b]
    restricted.extend(bits(x&mask for x in units)<<size for mask in ([1,2] if delta else [1,2,4]))
    e=[];f=[]
    for i,p in enumerate(b[2:]):
        if p in W:
            restricted.append(1<<(i+2))
            e.append(1<<(size+i+2))
            f.append(bits(pow(x,(p-1)//2,p)==p-1 for x in b))
        else:
            restricted.extend(rows[8+2*i:10+2*i])
    if delta:
        e.append(2)
        f.append(bits(x&4 for x in units)<<size)
    def coord(x,forms):
        return bits((x&r).bit_count()%2 for r in forms)
    pairs=[(coord(x,e),coord(x,f)) for x in kernel(restricted,2*size)]
    assert rank([a|(d<<len(e)) for a,d in pairs])==len(e)
    mat=[bits((a&y).bit_count()%2 for _,y in pairs) for a,_ in pairs]
    for i,row in enumerate(mat):
        assert not row&(1<<i)
        assert all(((row>>j)^(r>>i))&1==0 for j,r in enumerate(mat))
    return rank(mat)

def evaluate(m,n):
    u,v,w,L,H=data(m,n)
    b=basis_for(m,n,0)
    E=models(m,n)
    W=factors(w)
    k=len(W)
    delta=int(v%8==4)
    h=k+delta
    M=list(equations(E[0],b))
    N=list(equations(E[3],b))
    N.extend(1<<(i+b.index(q)) for q in W for i in [0,len(b)])
    d4=2*len(b)-rank(M)
    d2=2*len(b)-rank(N)
    common=2*len(b)-rank(M+N)
    # e(q) tests b valuations at primes over w. At 2 test valuation of a.
    e=[1<<(len(b)+b.index(q)) for q in W]
    if delta:e.append(2)
    assert rank(M+e)==rank(M+N)
    r4=d4-common
    r2=d2-common
    loss=h-r4-r2
    assert alternating(b,E[0],W,delta)==loss
    assert min(r4,r2,loss)>=0 and loss%2==0
    sq=int(isqrt(w)**2==w)
    assert r4>=1-sq and r2>=delta
    if d4==2:
        assert r4==1-sq
        assert d2==h+2*sq-loss
        if not sq and h==2:assert d2==2
    return (w,u,v,m,n,k,delta,sq,d4,d2,common,r4,r2,loss//2)

def run(X,out):
    tbl=[]
    for m in range(2,isqrt(X)+1):
        for n in range(1,m):
            if m*m+n*n>X:break
            if (m+n)%2 and gcd(m,n)==1:
                tbl.append(evaluate(m,n))
    tbl.sort()
    with open(out,'w') as f:
        c=csv.writer(f,lineterminator='\n')
        c.writerow('w u v m n k delta square d4 d2 common r4 r2 correction'.split())
        c.writerows(tbl)
    kinds=Counter()
    counts=Counter()
    first={}
    for row in tbl:
        w,u,v,m,n,k,delta,sq,d4,d2,common,r4,r2,t=row
        counts['total']+=1
        if d4==2:
            kinds[k,delta,sq,d2,t]+=1
            first.setdefault((k,delta,sq,d2,t),row[:5])
            if not sq and d2==2:
                counts['excluded']+=1
                if k==1 and factors(w)[0]==w:counts['prime']+=1
                elif k+delta==2:counts['composite direct']+=1
                else:counts['composite additional']+=1
    with open('additional.csv','w') as f:
        c=csv.writer(f,lineterminator='\n')
        c.writerow('w u v m n k delta square d4 d2 common r4 r2 correction'.split())
        for row in tbl:
            w,u,v,m,n,k,delta,sq,d4,d2,*rest=row
            if not sq and d4==d2==2 and factors(w)[0]!=w:c.writerow(row)
    print(counts)
    print('k delta sq d2 t count first(w,u,v,m,n)')
    for key in sorted(kinds):print(*key,kinds[key],first[key])

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    run(int(sys.argv[1]),sys.argv[2])
