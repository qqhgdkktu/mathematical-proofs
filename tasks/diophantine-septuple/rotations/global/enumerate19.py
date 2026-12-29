"""Enumerate Gaussian labels, with repetitions and at most one forced zero."""
from quad import *
from pathlib import Path
from collections import Counter
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"local"))
from local import testlocal
from functools import cache
@cache
def coeff(n):
 b,k=(2,n)if n%2 else(4,n//2)
 c=0
 for z in range(isqrt(k//8)+1):
    m=k-8*z*z
    for y in range(isqrt(m//b)+1):
       r=m-b*y*y
       if isqrt(r)**2==r:c+=(-1)**z*(1+(z>0))*(1+(y>0))*(1+(r>0))
 return c
@cache
def tn(d):return isqrt(d)**2!=d or coeff(isqrt(d))==0

@cache
def good(T):
 X=list(filter(lambda d:d!=1,T))
 if len(X)>7:return False
 return all(testlocal(X,p)for p in (2,3,5,13,17))
def check(expect19=True):
 solutions=[]
 viable=tn
 H=sorted([u for u in vertices()if viable(norm(u))],key=lambda x:(sf(norm(x))!=1,sf(norm(x)),norm(x)))
 N=list(map(norm,H));D=list(map(sf,N))
 print('vertices',len(H),len(set(N)),D.count(1),flush=True)
 def link(i,j):
    q=red(N[i]*N[j])
    if q==1:return 0
    if not viable(q)and D[i]!=D[j]:return 0
    if not local(mul(H[i],conj(H[j]))):return 0
    return 1 if viable(q) else 2
 E=[{}for x in H]
 for i in range(len(H)):
    for j in range(i,len(H)):
       v=link(i,j)
       if v:E[i][j]=v
 print('edges',Counter(k for L in E for k in L.values()),flush=True)
 C=Counter();Z=Counter()
 def rec(A,B,r):
    C[len(A)]+=1
    if len(A)==7:
       solutions.append([H[j] for j in A])
       Z[sum(D[j]==1 for j in A)]+=1
       return
    for i in B:
       t=r+sum(E[j][i]-1 for j in A)
       if t>1:continue
       if D[i]!=1 and not good(tuple(D[j]for j in A if D[j]!=1)+(D[i],)):continue
       rec(A+(i,),[j for j in B if j in E[i]],t)
 rec((),list(range(len(H))),0)
 print("prefix counts", [C[i] for i in range(8)],"square norms",Z)
 if expect19:assert len(solutions)==Z[7]==2
 return solutions
if __name__=="__main__":print(check())
