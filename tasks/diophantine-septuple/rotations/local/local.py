"""Local square-class criterion, for at most seven distinct nonzero vertices."""
from math import isqrt
from itertools import combinations
if not __debug__: raise RuntimeError("Run without -O.")
INERT={3:2,7:3,11:4,19:4,23:5,31:5,43:6,47:6,59:6,67:6}
SPLIT={17:4,41:5,89:6}
def prime(p):return p>1 and all(p%d for d in range(2,isqrt(p)+1))
def chi(n,q):
 assert n%q
 return int(pow(n,(q-1)//2,q)==q-1)
def valid2(a,b,c):
 return a+b<=2 and (c==0 if a+b else c<=3)
def valid_split(q,a,b,c):
 if q%8==5:return a+b<=2 and not(a and b)
 assert q%8==1
 o=(a+1)//2+(b+1)//2
 return o<=2 and c<=(2-o)*SPLIT.get(q,7)
def signs(N,p):
 # p odd, N is the primitive positive numerator of 1+x^2 times a square.
 assert N>0
 k=0
 while N%p==0:N//=p;k^=1
 return k,chi(N,p)
def testlocal(N,p):
 if p==2:
  def dyad(n):
   z=(n&-n).bit_length()-1
   u=(n>>z)%8
   assert u in (1,5)
   return z%2,int(u==5)
  V=[dyad(x) for x in N]
 else:V=[signs(x,p) for x in N]
 a,b,c=[V.count(t)for t in ((1,0),(1,1),(0,1))]
 if p==2:return valid2(a,b,c)
 if p%4==3:return not(a or b) and c<=INERT.get(p,7)
 return valid_split(p,a,b,c)
def clique(q):
 # Exhaust below the cutoff unless a seven-clique has already been found.
 assert prime(q) and (q%4==3 or q%8==1)
 square=bytearray(q)
 for i in range((q+1)//2):square[i*i%q]=1
 f=(lambda x,y:(1+x*y)%q) if q%4==3 else (lambda x,y:(x+y)%q)
 V=[x for x in range(1,q) if not square[f(x,x)]]
 assert len(V)==(q+1)//2 if q%4==3 else len(V)==(q-1)//2
 best=[]
 def visit(T,V):
  nonlocal best
  while len(T)+len(V)>len(best) and len(best)<7:
   v=V.pop()
   W=T+[v]
   if len(W)>len(best):best=W
   if len(best)==7:return
   visit(W,[u for u in V if square[f(u,v)]])
 visit([],V)
 assert len(set(best))==len(best)
 assert all(not square[f(x,x)]for x in best)
 assert all(square[f(x,y)]for x,y in combinations(best,2))
 return best
def census():
 small={}
 n=0
 for p in range(3,126**2+1,2):
  if not prime(p) or p%8==5:continue
  C=clique(p)
  n+=1
  if len(C)<7:small[p]=len(C)
 print('checked primes',n,'cliques smaller than seven',small)
 assert small=={**INERT,**SPLIT}
if __name__=='__main__':census()
