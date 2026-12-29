"""Enumerate orbits of seven independent norm classes supported at primes <= 53 or, via scan61.py, <= 61."""
from local import *
from operator import xor
from functools import reduce
from math import prod
from collections import Counter
A=(5,13,29,37,53)
B=(17,41)
P=A+(2,)+B
n=7
def rank(rows):
 basis={}
 for x in rows:
  while x:
   u=x&-x
   if u not in basis:
    basis[u]=x
    break
   x^=basis[u]
 return len(basis)
def ext(L,d):
 # Equal previous columns must have decreasing next bit, from left to right.
 links=[i for i in range(1,n) if all((r>>(i-1))&1==(r>>i)&1 for r in L)]
 for w in range(d+1):
  for s in combinations(range(n),w):
   if all(i not in links or i-1 in s for i in s):
    yield sum(1<<i for i in s)
def partial(L=()):
 if len(L)==len(A):
  h=reduce(xor,L,0)
  for r in ext(L,2):
   if valid2((r&~h).bit_count(),(r&h).bit_count(),(h&~r).bit_count()) and rank((*L,r))>=n-2:yield (*L,r)
  return
 for r in ext(L,2):yield from partial((*L,r))
def census():
 # At q, the unit-character row is the XOR of all prime rows
 # whose prime is a quadratic nonresidue mod q, omitting q itself.
 Q=A+B+tuple(INERT)
 X={q:[i for i,p in enumerate(P[:-2]) if q!=p and chi(p,q)] for q in Q}
 F={q:[q!=p and chi(p,q) for p in B] for q in Q}
 Y=[i for i in range(1<<n) if i.bit_count()<=4]
 count=Counter();examples=[]
 for L in partial():
  count['prefixes']+=1
  Z={q:reduce(xor,(L[j] for j in js),0)for q,js in X.items()}
  cond=[[] for i in range(4)]
  # When two vertices have odd valuation at q = 5 mod 8,
  # their unit characters must be equal. Group equations by unknown rows.
  for i,q in enumerate(A):
   if L[i].bit_count()!=2:continue
   a,b=F[q]
   cond[a+2*b].append((L[i],(Z[q]&L[i]).bit_count()%2))
  if any(k for r,k in cond[0]):continue
  def mask(z,cs):
   return all((z&x).bit_count()%2==k for x,k in cs)
  allowed2=[x for x in Y if mask(x,cond[2])]
  for u in ext(L,4):
   if not mask(u,cond[1]):continue
   for v in allowed2:
    if not mask(u^v,cond[3]):continue
    for q in INERT:
     a,b=F[q]
     z=Z[q]^(u if a else 0)^(v if b else 0)
     if z.bit_count()>INERT[q]:break
    else:
     for x,q in zip((u,v),B):
      a,b=F[q]
      z=Z[q]^(u if a else 0)^(v if b else 0)
      if not valid_split(q,(x&~z).bit_count(),(x&z).bit_count(),(z&~x).bit_count()):break
     else:
      S=L+(u,v)
      if rank(S)!=n:continue
      if v not in ext(L+(u,),4):continue
      D=tuple(prod(l for l,w in zip(P,S)if w>>i&1)for i in range(n))
      assert all(testlocal(D,q) for q in P+tuple(INERT)+tuple(SPLIT))
      cols=[tuple((r>>i)&1 for r in S)for i in range(n)]
      assert cols==sorted(cols,reverse=True)
      examples.append(D)
      count[tuple(p for p,r in zip(P,S) if not r)]+=1
 assert len(set(tuple(sorted(x))for x in examples))==len(examples)
 print(P,count, 'orbits',len(examples))
 return examples
if __name__=='__main__':
 from pathlib import Path
 saved=[tuple(map(int,s.split())) for s in Path(__file__).with_name('candidates17.txt').read_text().splitlines()]
 assert census()==saved and len(saved)==17 and all(any(d%53==0 for d in D) for D in saved)
