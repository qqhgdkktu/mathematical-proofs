from descent import *
from collections import Counter

def orientations():
    seen=set()
    for a,b,c in combinations(range(1,8),3):
        if a^b==c:continue
        L=tuple(sorted([a^b,a^c,b^c]))
        if L not in seen:
            seen.add(L);yield(a,b,c,a^b,a^c,b^c,a^b^c)
B=list(orientations())
assert len(B)==7
# Indices of three variables, then three pairs and triple, recoded to 0..6
L=[(0,1,3),(0,2,4),(1,2,5),(0,5,6),(1,4,6),(2,3,6)]

@cache
def forced(U):
    if len(U)<2:return U
    for line in L:
        if U.issubset(line):return frozenset(line)
    if len(U)==2:return U
    return frozenset(range(7))

@lru_cache(120000)
def possible(q,T):
    if not all(T):return False
    R=forced(frozenset(i for i,t in enumerate(T) if not t.intersection((0,q))))
    if any(not T[i].difference((0,q)) for i in R):return False
    if len(R)<3:return True
    if len(R)==3:
        i,j,k=sorted(R)
        return any(x*y%q in T[k] for x in T[i] if 0<x<q for y in T[j] if 0<y<q)
    a,b,c,ab,ac,bc,abc=(s.difference((0,q)) for s in T)
    for x in a:
        for y in b:
            xy=x*y%q
            if xy not in ab:continue
            for z in c:
                if x*z%q in ac and y*z%q in bc and xy*z%q in abc:
                    return True
    return False

@lru_cache(100000)
def directed(q,T):
    if not possible(q,T):return False
    if not any(t.intersection((0,q)) for t in T):return True
    # Propagate mandatory signs, enough for a sound exclusion.
    signs=[{(-1 if k==q else 1 if k==0 else 0) for k in s} for s in T]
    for i,j,k in L:
        if not any(x*y<0 or (x+y>0)-(x+y<0) in signs[k] for x in signs[i] for y in signs[j]):
            return False
    return True

def refine(D,qs,live,debug=False):
    live=[(h,tuple(2*i+((s>>j)&1) for j,i in enumerate(idx))) for h,idx in live for s in range(64)]
    for q in qs:
        pools=[direct(d,q) for d in D]
        nxt=[]
        for h,idx in live:
            T=tuple(pools[i-1][idx[i-1]] for i in h)
            if directed(64 if q==2 else q,T):nxt.append((h,idx))
        if debug and len(nxt)<len(live):print('D',q,len(nxt),flush=True)
        live=nxt
        if not live:break
    return live,q

def sieve(D,qs,debug=False):
    live=[(h,i) for i in product(*(range(len(classes(d))) for d in D)) for h in B]
    for q in qs:
        pools=[options(d,q) for d in D]
        nxt=[]
        for h,idx in live:
            T=tuple(pools[i-1][idx[i-1]] for i in h)
            if possible(64 if q==2 else q,T):nxt.append((h,idx))
        if debug and len(nxt)<len(live):print(q,len(nxt),flush=True)
        live=nxt
        if not live:break
    if live:return refine(D,qs,live,debug)
    return live,q
