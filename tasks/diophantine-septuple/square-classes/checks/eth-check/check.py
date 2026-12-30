"""Finite witness check. Run in this folder with python3 -B check.py."""
import contextlib, csv, io, lzma, math, os, runpy, sys
from pathlib import Path
from itertools import combinations as choose
from collections import Counter
ROOT=Path(__file__).resolve().parent
G=ROOT.parent/'graph'
sys.path.insert(0,str(G))
from controls import Q,adj,canon,bad
from graph import residue
os.chdir(G)
sys.argv=['controls.py']
with contextlib.redirect_stdout(io.StringIO()):
    data=runpy.run_path('controls.py',run_name='__main__')
os.chdir(ROOT)
with lzma.open(G/'sextuples.csv.xz','rt') as f:
    bank=[tuple(map(Q,r['entries'].split())) for r in csv.DictReader(f)]
assert len(bank)==4388
known=set(map(canon,list(data['rows'].values())+list(data['extra'].values())))
base=set()
for r in known:
    [(f,g)]=bad(r)
    base.update(map(canon,choose([v for v in r if v not in (f,g)],4)))
orig={abs(x) for r in bank+list(known) for x in r}
pool=[v for x in sorted(orig|data['generated']) for v in (x,-x)]
assert len(base)==678 and len(pool)==252612
P=(13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83)
ALL=(2,3,5,7,11)+P
def local(x,y,p):
    # For r=a/b, r is a p-adic square iff a*b is, since b^2 is a square.
    r=1+x*y
    n=r.numerator*r.denominator
    if n==0:return True
    e=0
    while n%p==0:
        n//=p
        e+=1
    return e%2==0 and (n%8==1 if p==2 else pow(n,(p-1)//2,p)==1)
def survives(x,y):
    # Record every local obstruction for the surviving edges.
    return frozenset(p for p in ALL if not local(x,y,p))
tests=[]
for p in P:
    classes=[bytearray((len(pool)+7)//8) for i in range(p+1)]
    for i,v in enumerate(pool):
        classes[residue(v,p)][i//8]|=1<<(i%8)
    masks=[int.from_bytes(b,'little') for b in classes]
    squares={i*i%p for i in range(p)}
    ok=[sum(masks[j] for j in range(p+1) if j==p or (1+i*j)%p in squares) for i in range(p)]
    tests.append((p,ok))
def histogram(q,vs):
    neighbors=[set() for _ in vs]
    for i,j in choose(range(len(vs)),2):
        if adj(vs[i],vs[j]):
            neighbors[i].add(j)
            neighbors[j].add(i)
    n=len(vs)
    m=sum(map(len,neighbors))//2
    w=sum(math.comb(len(v),2) for v in neighbors)
    t=sum(len(neighbors[i]&neighbors[j]) for i in range(n) for j in neighbors[i])//6
    coefficients=[math.comb(n,3)-m*(n-2)+w-t,m*(n-2)-2*w+3*t,w-3*t,t]
    brute=Counter()
    for a,b,c in choose(vs,3):
        brute[adj(a,b)+adj(a,c)+adj(b,c)]+=1
    assert coefficients==[brute[i] for i in range(4)]
    return coefficients
mode=('safe','no poles','no zeros','no poles at 13','no zeros at 13')
N=Counter()
H={k:[0]*4 for k in mode}
possible=[]
late=[]
real=[]
walls=[]
zero=[]
poles=[]
for q in sorted(base):
    mask=(1<<len(pool))-1
    for p,ok in tests:
        for x in q:
            r=residue(x,p)
            if r!=p:mask&=ok[r]
    outer=[]
    groups={k:[] for k in mode}
    while mask:
        l=mask&(-mask)
        v=pool[l.bit_length()-1]
        mask^=l
        N['passed']+=1
        if v in q:continue
        obs=frozenset().union(*(survives(x,v) for x in q))
        outer.append((v,obs))
        if not all(adj(x,v) for x in q):
            walls.append(obs)
            continue
        assert not obs
        pbad={p for p in P if any(x.denominator%p==0 for x in (*q,v))}
        zbad={p for p in P if any(x.denominator%p and v.denominator%p and (1+x*v).numerator%p==0 for x in q)}
        if 13 in pbad:poles.append((q,v))
        if 13 in zbad:zero.append((q,v))
        for k,cond in zip(mode,(True,not pbad,not zbad,13 not in pbad,13 not in zbad)):
            if cond:groups[k].append(v)
    for k,vs in groups.items():
        N[k]+=len(vs)
        H[k]=[x+y for x,y in zip(H[k],histogram(q,vs))]
    edgeobs={(x,y):survives(x,y) for (x,_),(y,_) in choose(outer,2)}
    for (x,j),(y,k),(z,l) in choose(outer,3):
        possible.append(j|k|l|edgeobs[x,y]|edgeobs[x,z]|edgeobs[y,z])
        row=(*q,x,y,z)
        if not possible[-1]:late.append(row)
        if all(1+a*b>=0 for a,b in choose(row,2)):
            real.append(possible[-1])
assert N['passed']-len(walls)-N['safe']==20
assert N['passed']==4630 and N['safe']==3083 and H['safe']==[2198,2101,680,0]
print('mask survivors',N['passed'])
for k in mode:print(k,N[k],H[k])
for label,w in [('pole',poles),('zero',zero)]:
    q,v=w[0]
    print('p=13',label,'example',*map(str,q),'+',str(v))
print('rejected neighbors',len(walls),'with no recorded obstruction',walls.count(frozenset()))
print('potential triangles',len(possible),'with no recorded obstruction',possible.count(frozenset()))

assert len(late)==1
print('real survivors',len(real),'obstructions through 83',sum(bool(s) for s in real))
print('maximum first failed prime after masking and real test',max(min(s) for s in real))
assert all(real) and len(real)==37032 and len(possible)==53048
for row in late:
    assert list(map(str,row))==(ROOT/'witness.tsv').read_text().split()
    assert all(local(a,b,p) for a,b in choose(row,2) for p in ALL)
    print('failed real edges',[(i+1,j+1) for i,j in choose(range(7),2) if 1+row[i]*row[j]<0])
    edges=bad(row)
    print('failed rational edges',len(edges))
    for a,b in edges:
        p=next(p for p in range(89,2000,2) if all(p%d for d in range(3,math.isqrt(p)+1,2)) and not local(a,b,p))
        print('first failure above 83',row.index(a)+1,row.index(b)+1,p)
    assert len(edges)==7
    r=1+row[1]*row[6]
    assert r>0 and (r.numerator*pow(r.denominator,-1,89))%89==14 and not local(row[1],row[6],89)
    assert 1+row[5]*row[6]<0
# A small certificate, with no minimality claim.
unique=sorted(set(real),key=lambda z:(len(z),sorted(z)))
left=unique[:]
chosen=[]
while left:
    best=max(ALL,key=lambda p:sum(p in s for s in left))
    chosen.append(best)
    left=[s for s in left if best not in s]
for p in chosen[:]:
    if all(s.intersection(set(chosen)-{p}) for s in unique):
        chosen.remove(p)
assert all(s.intersection(chosen) for s in unique)
print('extra local tests eliminating all real survivors',chosen)
print('after extra tests',sum(not s.intersection(chosen) for s in real))
# Recompute from scratch using no residue masks above 67. This is necessary
# for a statement about *all* tuples surviving the smaller prime prefixes.
from functools import lru_cache
@lru_cache(maxsize=25000)
def prefix(a,b):
    if 1+a*b<0:return 0
    return next((p for p in ALL if not local(a,b,p)),100)
rows67=[]
upper=(71,73,79,83)
for q in sorted(base):
    mask=(1<<len(pool))-1
    for p,ok in tests:
        if p>67:continue
        for a in q:
            r=residue(a,p)
            if r!=p:mask&=ok[r]
    outer=[]
    while mask:
        l=mask&(-mask)
        v=pool[l.bit_length()-1]
        mask^=l
        if v not in q and all(prefix(a,v)>67 for a in q):
            outer.append(v)
    for t in choose(outer,3):
        if all(prefix(a,b)>67 for a,b in choose(t,2)):
            row=(*q,*t)
            fail=min(prefix(a,b) for a,b in choose(row,2))
            assert fail in upper
            rows67.append((fail,row))
counts=[(p,sum(f>p for f,r in rows67)) for p in (67,*upper)]
assert counts==[(67,150),(71,22),(73,17),(79,3),(83,0)]
print('real plus all finite primes through cutoff',counts)
f,row=max(rows67,key=lambda x:x[0])
print('smallest prime cutoff with real place',f)
assert list(map(str,row))==(ROOT/'boundary.tsv').read_text().split()
print('boundary rational failures',len(bad(row)))
