"""Extend the Gaussian support calculation through 23. Run as a separate process."""
from final19 import add,red,mul as times,tor,sc,rank,globalbits,sq,Q,label
from enumerate19 import check,coeff
from quad import P as support,I as inert,norm,sf
from math import gcd,isqrt
from functools import cache
from laws import small_primes
from pathlib import Path
from collections import Counter
import json,ast
base=Path(__file__).resolve().parent
cert=json.loads((base/'cert23.json').read_text())
G={int(k):[tuple(map(Q,t))for t in V] for k,V in cert['bases'].items()}
R={(k,d):(Q(x),Q(y))for k,d,x,y in cert['points']}
active_tests={int(p):set(map(tuple,V))for p,V in cert['tests'].items()}
def xs(x,y):return x*y//gcd(x,y)**2
def edge(x,y):return xs(x[0],y[0]),xs(x[1],y[1])
def allpairs(T):return sorted({edge(a,b) for a in T for b in T+((1,1),) if a!=b})
def ranktest(k):
 pts=G[k]
 L=tor(k)+[(x,x-k)for x,y in pts]
 assert all(y*y==x*(x*x-k*k)for x,y in pts)
 S=[-1,2]+[p for p in small_primes(k)if p!=2]
 N=len(S)
 cols=[(s,1)for s in S]+[(1,s)for s in S]
 equations=[]
 for p in [0]+S[1:]:
  n=1 if p==0 else 3 if p==2 else 2
  def bits(A):
   a,b=A
   return sc(a,p)+(sc(b,p)<<n)
  local=list(map(bits,tor(k)))
  if p==2:
   for x in range(-100,101):
    y=x*(x-k)*(x+k)
    if y and not sc(y,2):
       local.append(bits((x,x-k)))
       if rank(local)==n:break
  assert rank(local)==n
  for dot in range(1,1<<(2*n)):
   if any((v&dot).bit_count()%2 for v in local):continue
   equations.append(sum(((bits(A)&dot).bit_count()%2)<<j for j,A in enumerate(cols)))
 V=[globalbits(a,S)+(globalbits(b,S)<<N)for a,b in L]
 assert all(not ((z&v).bit_count()%2)for z in equations for v in V)
 return rank(V),2*N-rank(equations)
@cache
def angles2(k,d,p):
 n=(p+1)//((p+1)&-(p+1))
 roots={i*i%p:i for i in range(p)}
 if k%p==0:return frozenset({(0,1),(0,p-1)})
 active=(k,d) in active_tests[p]
 if active:
    A=times(red(R[k,d],p),n,k,p)
    C={A}
    for T in G[k]:
       W=times(red(T,p),2*n,k,p)
       stack=list(C)
       while stack:
          z=add(stack.pop(),W,k,p)
          if z not in C:C.add(z);stack.append(z)
    X={None if t is None else t[0]for t in C}
 out=set()
 for c in range(p):
    z=(1-c*c)%p
    if z not in roots or (k*c)%p not in roots:continue
    if (d if c==p-1 else 2*d*(1+c))%p not in roots:continue
    x=-k*c%p;t=times((x,roots[x*(x*x-k*k)%p]),n,k,p)
    if active and (t[0] if t else None)not in X:continue
    u=roots[z];out.update([(c,u),(c,-u%p)])
 return frozenset(out)
def joint2(T,p):
 F={e:angles2(*e,p)for e in allpairs(T)}
 def rec(D):
    if not D:return True
    j=min(D,key=lambda j:len(D[j]))
    for c,s in D[j]:
       L={i:[(a,b)for a,b in D[i]if ((a*c+b*s)%p,(a*s-b*c)%p)in F[edge(i,j)]]for i in D if i!=j}
       if all(L.values())and rec(L):return True
    return False
 return rec({e:F[e] for e in T})
def prime(p):return all(p%i for i in range(2,isqrt(p)+1))

def certificate():
 assert len(R)==33 and len(G)==31 and set(R)==set.union(*active_tests.values())
 for k,d in R:
    r,t=ranktest(k)
    assert r==t==len(G[k])+2
    x,y=R[k,d]
    assert y*y==x*(x*x-k*k)
    assert (x==0 and d==2) or (x<0 and sq(-x) and sq(-2*k*d*(x-k)))
 print('verified curves',len(G),'point classes',len(R))
def rows():
 assert max(support)==19 and 23 not in inert
 support.append(23);inert.append(23)
 L=check(expect19=False)
 assert len(L)==1112
 A=set()
 for H in L:
    T=tuple(sorted(label(x) for x in H if sf(norm(x))==1))
    assert len(set(k for k,d in T))==len(T)
    A.add(T)
 print('distinct lists of strong labels',sorted(Counter(map(len,A)).items()))
 assert coeff(17)==-8 and coeff(2737)==-32
 B=sorted(T for T in A if not any((k,1)in allpairs(T)for k in (17,2737)))
 print('after forced zero test',len(B))
 assert len(B)==116
 return B
if __name__=='__main__':
 certificate()
 L=rows()
 assert L==[ast.literal_eval(l)for l in (base/'pre23.txt').read_text().splitlines()]
 for p in active_tests:
    assert prime(p) and p%8==7
    assert all(k%p and d%p for k,d in active_tests[p])
    L=[T for T in L if joint2(T,p)]
    print('prime',p,'remaining',len(L))
 assert not L
 print('EXCLUDED all supports through 23')
