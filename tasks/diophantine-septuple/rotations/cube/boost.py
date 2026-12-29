from sieve import *
import json
witness={int(d):[tuple(map(Q,t))for t in V] for d,V in json.load(open('basis.json')).items()}
target={257:31,6439:31,31:257,1081:31,2191:113,1217:31}
assert set(target)==set(witness)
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
 pts=witness[d]
 L=tor(d)+[(x,x-d)for x,y in pts]
 assert all(y*y==x*(x*x-d*d)for x,y in pts)
 S=[-1,2]+list(factors(d))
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
 t,=[k for k in range(1<<len(V)) if xorbits(k,V)==2<<N]
 return t
def xorbits(z,V):
 t=0
 for i,v in enumerate(V):
  if z>>i&1:t^=v
 return t
def add(P,Q,a,p):
 if P is None:return Q
 if Q is None:return P
 x,y=P;u,v=Q
 if x==u:
  if (y+v)%p==0:return None
  m=(3*x*x+a)*pow(2*y,-1,p)%p
 else:m=(y-v)*pow(x-u,-1,p)%p
 t=(m*m-x-u)%p
 return (t,(m*(x-t)-y)%p)
def mul(P,k,a,p):
 t=None
 while k:
  if k&1:t=add(t,P,a,p)
  k>>=1;P=add(P,P,a,p)
 return t

@cache
def extra(d,p):
    t=index(d)
    sq=field(p)
    N=1+sum(len(sq.get(x*(x*x-d*d)%p,())) for x in range(p))
    k=N//(N&-N)
    a=-d*d%p
    A=None;C={None}
    for i,(x,y) in enumerate([(Q(0),Q(0)),(Q(d),Q(0))]+witness[d]):
        G=None if x.denominator%p==0 else (x.numerator*pow(x.denominator,-1,p)%p,y.numerator*pow(y.denominator,-1,p)%p)
        W=mul(G,k,a,p)
        if (t>>i)&1:A=add(A,W,a,p)
        W=add(W,W,a,p)
        stack=list(C)
        while stack:
            v=add(stack.pop(),W,a,p)
            if v not in C:C.add(v);stack.append(v)
    X={add(A,T,a,p) for T in C}
    W={None if v is None else v[0]for v in X}
    def proj(r):
        if r in [0,p]:return None
        x=d*(r*r+1)*pow(2*r,-1,p)%p
        y=sq[x*(x*x+a)%p][0]
        T=mul((x,y),k,a,p)
        return None if T is None else T[0]
    return frozenset(r for S in direct(d,p) for r in S if proj(r) in W)

def improved(d,q):
    pools=direct(d,q)
    if d not in witness or q==2 or d%q==0:return pools
    u=extra(d,q)
    return tuple(s&u for s in pools)
