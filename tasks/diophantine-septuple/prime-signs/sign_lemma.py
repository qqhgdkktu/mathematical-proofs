"""Finite sign lemma, exact with the Python standard library (3.10+).
Column masks use row zero through row five as bits, row six positive.
Flipping a row is allowed because the witness signs can be flipped with it.
"""
from collections import Counter
from itertools import combinations, permutations, product

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

def extensions(rows):
    # Within each block of identical old columns, put new 1 bits first.
    # This retains one representative of every choice up to column order.
    same=sum(1<<j for j in range(12)
             if all(((r>>j)&3) in (0,3) for r in rows))
    for ids in combinations(range(13),6):
        x=sum(1<<j for j in ids)
        if ((x>>1) & ~x & same)==0 and all((r&x).bit_count()==3 for r in rows):
            yield rows+(x,)

def form(rows):
    return tuple(sorted(sum(((r>>j)&1)<<i for i,r in enumerate(rows)) for j in range(13)))

def cases():
    rows=[()]
    sizes=[1]
    for _ in range(6):
        rows=[s for r in rows for s in extensions(r)]
        sizes.append(len(rows))
    assert sizes==[1,1,1,4,21,299,3808]
    distinct={form(r) for r in rows if len(set(form(r)))==13}
    assert len(distinct)==3234
    return distinct

def act(pi,x):
    bits=sum(((x>>j)&1)<<pi[j] for j in range(6))
    return min(bits,127-bits)

def zeros(cols,z):
    return sum(sum(a*(-1 if c>>j&1 else 1) for j,a in enumerate(z))==0 for c in cols)

def classify(data):
    transforms=[[act(pi,x) for x in range(64)] for pi in permutations(range(7))]
    while data:
        c=min(data)
        orbit={tuple(sorted(tr[x] for x in c)) for tr in transforms}
        assert orbit<=data
        data.difference_update(orbit)
        zcount,z=max((zeros(c,z),z) for z in product((-1,0,1),repeat=7)
                     if any(z) and sum(z)%2==0 and z<tuple(-j for j in z))
        assert zcount>=8
        yield len(orbit),c,z,zcount

def independent():
    # Build multiplicities of prefixes directly. The new row splits each old
    # cell in two. No column masks, permutations or orbit classification enter
    # this recursion. Sum of the new negative cells = 6, old intersections = 3.
    def gen(cells,r):
        if r==6:
            if len(cells)==13:
                yield tuple(sorted(cells))
            return
        items=list(cells.items())
        def split(j,new,sizes):
            if j==len(items):
                if not any(sizes):
                    yield from gen(new,r+1)
                return
            mask,num=items[j]
            for k in range(min(num,sizes[0])+1):
                rest=[sizes[0]-k]+[sizes[i+1]-k*((mask>>i)&1) for i in range(r)]
                if min(rest)<0:
                    continue
                nxt=new.copy()
                if k:
                    nxt[mask+(1<<r)]=k
                if k<num:
                    nxt[mask]=num-k
                yield from split(j+1,nxt,rest)
        yield from split(0,{},[6]+[3]*r)
    return set(gen({0:13},0))

def direct(data):
    # Independently cover each surviving configuration, without orbit symmetry.
    pending=set(data)
    for z in product((-1,0,1),repeat=7):
        if not any(z) or sum(z)%2:
            continue
        masks={j for j in range(64) if 2*sum(z[k] for k in range(6) if j>>k&1)==sum(z)}
        pending={c for c in pending if len(masks.intersection(c))<8}
        if not pending:
            return
    raise AssertionError(pending)

if __name__=='__main__':
    data=cases()
    assert data==independent()
    direct(data)
    print("Both enumerations and the independent witness test agree:",len(data))
    for size,cols,z,count in classify(data):
        print(size,cols,z,count)
