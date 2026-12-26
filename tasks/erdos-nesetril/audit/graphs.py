from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(HERE))
if not __debug__: raise RuntimeError("Run these extra tests without -O")
from itertools import combinations,product
from verify_pairs import pair_types
from collections import Counter

def adj(order,edges):
    A=[set() for _ in range(order)]
    for x,y in edges:A[x].add(y);A[y].add(x)
    return A

d=7
C=16
types=set(pair_types(d,C))
def check(G,R,regular=False):
    r=list(map(len,R))
    V=[x for x,v in enumerate(r) if v]
    n=sum(r)//2
    B=[sum(r[u] for u in g) for g in G]
    L={}
    for x in V:
        for y in R[x]:
            if y<x:continue
            u=G[x]|G[y]
            t=G[x]&G[y]
            X=u-{x,y}
            loss=d*len(t)+sum(len(G[v]&X) for v in X)//2
            if regular:
                direct=sum(1 for a,g in enumerate(G) for b in g if b>a and (a in u or b in u))-1
                assert direct==2*d*(d-1)-loss
            if loss>C:return False
            E=B[x]+B[y]-r[x]-r[y]-n+1
            assert E==sum(len(R[v]&X) for v in X)//2+sum(r[v] for v in t)
            assert 0<=E<=loss
            L[x,y]=L[y,x]=loss
    for x in V:
        rx=r[x]
        S=Counter()
        for y in V:
            if x==y:continue
            s=r[y];j=int(y in G[x]);k=int(y in R[x])
            a=len(R[x]&G[y]);b=len(R[y]&G[x]);z=len(R[x]&R[y]); c=len((G[x]&G[y])&(R[x]|R[y]))
            assert (rx,s,j,k,a,b,z,c) in types or (s,rx,j,k,b,a,z,c) in types
            S['red']+=k
            S['blue']+=j-k
            S['a']+=a
            S['b']+=b-j*s
            S['z']+=z-k*s
            S['common']+=c
            S['E']+=(rx*j-k+a)*s
            S['cost']+=a*(2*(c-1)+(2*d+1-C//d)*j)
            for h in range((rx+1)//2):
                if not j:S[h]+=(s-b)*((a<=h)-(a>=rx-h))
        assert S['red']==rx and S['b']==S['z']==-rx
        assert S['blue']<=d-rx and S['a']<=(d-1)*rx and S['common']<=d*(d-1)
        assert all(S[h]<=0 for h in range((rx+1)//2))
        D=sum(L[x,u] for u in R[x])
        E=S['E']-rx*(n-1)
        assert E==sum(B[x]+B[u]-rx-r[u]-n+1 for u in R[x])
        assert 0<=E<=D and S['cost']<=2*D
        if regular:
            assert D==45 and S['cost']==90 and E==21
    for i in set(r)-{0}:
        assert sum(len(R[x]&R[y]) for x,y in combinations(V,2) if r[x]==r[y]==i)==sum(sum(r[w]==i for w in R[x])*(sum(r[w]==i for w in R[x])-1)//2 for x in V)
    return True

def exhaust():
    P=list(combinations(range(5),2))
    cnt=Counter()
    for col in product(range(3),repeat=10):
        cnt['all']+=1
        Q=[p for p,v in zip(P,col) if v==2]
        G=adj(5,[p for p,v in zip(P,col) if v])
        if not Q:continue
        if not all({a,b}&(G[x]|G[y]) for (x,y),(a,b) in combinations(Q,2)):continue
        cnt['cliques']+=1
        if check(G,adj(5,Q)):cnt['screened']+=1
    print(cnt)

def witness():
    blocks=[list(range(i*4,i*4+4)) for i in range(7)]
    edges=[e for b in blocks for e in combinations(b,2)]
    edges+=[(v,28+j*4+h) for b in blocks for j,v in enumerate(b) for h in range(4)]
    G=adj(44,edges)
    assert set(map(len,G))=={7}
    assert check(G,adj(44,list(combinations(blocks[0],2))),True)
    print("K4 tight case PASS")
witness()
exhaust()
