from sieve import *
from tunnell import coefficients
from boost import improved,target
from collections import defaultdict
from functools import cache
def star(a,b):return a*b//(gcd(a,b)**2)
def squarefree(B):
    good=bytearray(b'\x01')*(B+1)
    for p in range(2,B+1):
        if not good[p]:continue
        stride=p*p if p%8 in (1,7) else p
        good[stride::stride]=bytes(B//stride)
    return {i for i in range(2,B+1) if good[i]}
def planes(B):
    V=squarefree(B)
    G=defaultdict(list)
    for n in V:G[factors(n)[-1]].append(n)
    N=defaultdict(set)
    for g in G.values():
        for a,b in combinations(g,2):
            c=star(a,b)
            if c in V:
                N[a].update((b,c));N[b].update((a,c));N[c].update((a,b))
    # generate ordered bases
    candidates=[]
    for a in N:
        for b in N[a]:
            if b<=a:continue
            c=star(a,b)
            if c<=b:continue
            for d in N[a]&N[b]&N[c]:
                if d<=b or d==c:continue
                e,f,k=star(a,d),star(b,d),star(c,d)
                if d>=min(e,f,k):continue
                candidates.append((a,b,c,d,e,f,k))
    return sorted(candidates,key=lambda s:(max(s),s))
def search(bound=10**6,lower=0):
    P=planes(bound)
    P=[D for D in P if max(D)>lower]
    print('range',lower,'< max D <=',bound,'planes',len(P),'classes',len(set(x for p in P for x in p)),flush=True)
    stats=Counter()
    qs=[2]+[p for p in primes(257) if p%8!=3]
    coeff=coefficients(bound)
    @cache
    def valid(d):
        return bool(classes(d)) and (d%8==7 or not coeff(d))
    for D in P:
        if not all(valid(d) for d in sorted(D)):continue
        # Always include every odd prime dividing any of the classes.
        checks=qs+sorted({p for d in D for p in factors(d) if p>257})
        live,q=sieve(D,checks)
        if live:
            after=live
            for d0 in D:
                if d0 not in target:continue
                q0=target[d0]
                pools=[improved(d,q0) if d==d0 else direct(d,q0) for d in D]
                after=[(h,idx) for h,idx in after if directed(q0,tuple(pools[i-1][idx[i-1]] for i in h))]
                if not after:break
            if after:
                print('live',max(D),D,after,flush=True)
                stats['live']+=1
            else:
                print('boost class',d0,'prime',q0,D,'remaining before',live,flush=True)
                stats['boost']+=1
        else:stats[q]+=1
    print('individual survivors',sum(stats.values()),'eliminated by joint descent',sum(stats.values())-stats['boost']-stats['live'])
    print('OUT',stats)
    if bound==10**6 and lower==0:
        assert len(P)==66095 and sum(stats.values())==223 and stats['boost']==2 and not stats['live']
        print('EXCLUDED',bound)
    if bound==1500000 and lower==10**6:
        assert len(P)==62203 and sum(stats.values())==143 and stats['boost']==4 and not stats['live']
        print('EXCLUDED',lower,'to',bound)
if __name__=='__main__':search(*map(int,sys.argv[1:]))
