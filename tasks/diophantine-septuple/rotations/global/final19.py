"""Check every surviving clique through 19, using full rational 2-descent."""
from fractions import Fraction as Q
from functools import lru_cache
from math import gcd,isqrt
from enumerate19 import check
from laws import small_primes
from quad import norm
def mod(x,p):return x.numerator*pow(x.denominator,-1,p)%p
def sq(x):return x>=0 and isqrt(x.numerator)**2==x.numerator and isqrt(x.denominator)**2==x.denominator
def pt(x,y):return Q(x),Q(y)
R={323:pt('-5776/25','428868/125'),935:pt('-27225/289','44358600/4913'),
   1045:pt(0,0),1615:pt('-636804/10201','13136917794/1030301')}
G={323:[pt('7225/16','429165/64'),pt('8993/16','697935/64')],
   935:[R[935]],1045:[pt('4225/4','39975/8')],
   1615:[pt('73702225/1764','632260739825/74088')]}
def add(P,T,k,p):
 if not P:return T
 if not T:return P
 x,y=P;u,v=T
 if u==x:
    if (y+v)%p==0:return None
    h=(3*x*x-k*k)*pow(2*y,-1,p)%p
 else:h=(v-y)*pow(u-x,-1,p)%p
 z=(h*h-x-u)%p
 return z,(h*(x-z)-y)%p
def mul(A,n,k,p):
 r=None
 while n:
    if n&1:r=add(r,A,k,p)
    A=add(A,A,k,p);n//=2
 return r
def red(P,p):
 if P is None or P[0].denominator%p==0:return None
 return tuple(mod(v,p)for v in P)
def tor(d):return [(-1,-d),(d,2)]
def rank(V):
 b={}
 for v in V:
  while v:
   t=v.bit_length()
   if t in b:v^=b[t]
   else:b[t]=v;break
 return len(b)
def sc(a,p):
 if p==0:return int(a<0)
 k=0
 while a%p==0:a//=p;k^=1
 if p==2:return 4*k+{1:0,3:1,5:2,7:3}[a%8]
 return 2*k+int(pow(a,(p-1)//2,p)!=1)
def globalbits(a,S):
 a=a.numerator*a.denominator
 v=0
 if a<0:v=1;a=-a
 for i,p in enumerate(S[1:],1):
  while a%p==0:a//=p;v^=1<<i
 assert isqrt(a)**2==a
 return v
@lru_cache(None)
def index(d):
 pts=G[d]
 L=tor(d)+[(x,x-d)for x,y in pts]
 assert all(y*y==x*(x*x-d*d)for x,y in pts)
 S=[-1,2]+list(small_primes(d))
 N=len(S)
 cols=[(s,1)for s in S]+[(1,s)for s in S]
 equations=[]
 for p in [0]+S[1:]:
  n=1 if p==0 else 3 if p==2 else 2
  def bits(A):
   a,b=A
   if p:return sc(a,p)+(sc(b,p)<<n)
   return sc(a,0)+(sc(b,0)<<n)
  local=list(map(bits,tor(d)+([(1,5)]if p==2 else [])))
  assert rank(local)==n
  for dot in range(1,1<<(2*n)):
   if any((v&dot).bit_count()%2 for v in local):continue
   equations.append(sum(((bits(A)&dot).bit_count()%2)<<j for j,A in enumerate(cols)))
 V=[globalbits(a,S)+(globalbits(b,S)<<N)for a,b in L]
 assert all(not ((z&v).bit_count()%2)for z in equations for v in V)
 assert rank(V)==len(V)==2*N-rank(equations)
 return len(V)
def projection(k,d,p,n):
 size=index(k)
 x,y=R[k]
 assert y*y==x*(x*x-k*k)
 assert (x==0 and d==2) or (x<0 and sq(-x) and sq(-2*k*d*(x-k)))
 assert p%8==7 and p+1==8*n and n%2 and k%p
 for T in G[k]:
    assert mul(red(T,p),2*n,k,p) is None
 A=mul(red(R[k],p),n,k,p)
 assert A is not None and A[1]==0
 print("K, quotient dimension, prime, projection",k,size,p,A)
 return A[0]
@lru_cache(None)
def angles(k,d,p,basis):
 n=(p+1)//8
 roots={i*i%p:i for i in range(p)}
 if k%p==0:
    assert not basis and d%p
    return frozenset({(0,1),(0,p-1)})
 assert d%p
 if basis: X=projection(k,d,p,n)
 out=set()
 for c in range(p):
    z=(1-c*c)%p
    if z not in roots or (k*c)%p not in roots:continue
    if (d if c==p-1 else 2*d*(1+c))%p not in roots:continue
    x=-k*c%p;t=mul((x,roots[x*(x*x-k*k)%p]),n,k,p)
    if basis and (t[0] if t else None)!=X:continue
    u=roots[z];out.update([(c,u),(c,-u%p)])
 return frozenset(out)
def joint(B,p,basis):
 labels=dict(B)
 def xor(a,b):return a*b//gcd(a,b)**2
 assert len(labels)==7 and all(labels[xor(k,h)]==xor(d,e) for k,d in B for h,e in B if h!=k)
 F={k:angles(k,d,p,k in basis) for k,d in B}
 def rec(A,D):
    if not D:return A
    j=min(D,key=lambda j:len(D[j]))
    for c,s in D[j]:
       L={i:[(a,b)for a,b in D[i]if ((a*c+b*s)%p,(a*s-b*c)%p)in F[xor(i,j)]]for i in D if i!=j}
       if all(L.values()):
          t=rec(A+[(j,c,s)],L)
          if t:return t
    return []
 print("domain sizes",[len(F[k]) for k in F])
 return rec([],F)

def squarefree(t):
 assert t>0
 p=2;d=1
 while p*p<=t:
    if t%p==0:
       d=d*p if d%p else d//p
       t//=p
    else:p+=1
 return d*t//gcd(d,t)**2
def label(H):
 k=isqrt(norm(H));assert k*k==norm(H)
 return k,(1 if k+H[0]==0 else squarefree(2*k*(k+H[0])))
def run():
 for L in check():
    B=list(map(label,L))
    print("labels",B)
    if B[0][0]==13:p,basis=151,{323,935,1045}
    else:p,basis=7,{1615}
    assert basis.issubset(dict(B))
    assert joint(B,p,set())
    assert not joint(B,p,basis)
    print("closed at",p)
 print("EXCLUDED all supports through 19")
if __name__=="__main__":run()
