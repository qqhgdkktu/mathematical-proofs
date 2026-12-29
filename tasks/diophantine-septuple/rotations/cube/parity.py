"""Simultaneous parity sieve for the four final planes in interval.log."""
from boost import *
import sys,ast
from pathlib import Path
w=Path(__file__).resolve().parent
sys.path.insert(0,str(w.parent/'last'))
from last import point,aq,psi,pi,mq,red,square
for key,pairs in json.loads((w/'support.json').read_text()).items():
 d=int(key)
 witness[d]=[tuple(map(Q,X))for X in pairs]
 assert index(d)>=4
from collections import defaultdict
def rt(x):
 assert x>0 and isqrt(x.numerator)**2==x.numerator and isqrt(x.denominator)**2==x.denominator
 return Q(isqrt(x.numerator),isqrt(x.denominator))
@cache
def lift(d):
 z=index(d);P=None
 for i,V in enumerate([(Q(0),Q(0)),(Q(d),Q(0))]+witness[d]):
    if z>>i&1:P=aq(P,V,-d*d)
 x,y=P;k=rt(x)
 s=2*(x+y/k);t=2*k*s
 A=(s,t)
 if pi(A,d)!=P:A=(s,-t)
 assert pi(A,d)==P and t*t==s*(s*s+4*d*d)
 return A,[psi(X,d)for X in witness[d]]
@cache
def table(d,p,depth):
 A,B=lift(d)
 # reduce projections
 a=4*d*d%p
 sq=field(p)
 N=1+sum(len(sq.get(x*(x*x+a)%p,())) for x in range(p))
 n=N//(N&-N)
 def plus(x,y):return add(x,y,a,p)
 def times(x,m):return mul(x,m,a,p)
 def pr(P):return times(point(P,p),n)
 U=pr(A);V=[pr(z)for z in B]
 space={None}
 for z in V:
    j=times(z,depth)
    stack=list(space)
    while stack:
       y=plus(stack.pop(),j)
       if y not in space:stack.append(y);space.add(y)
 masks=defaultdict(int)
 for i,c in enumerate(product(range(2),*(range(depth)for j in V))):
    Y=U if not c[0]else plus(U,(0,0))
    for j,v in zip(c[1:],V):Y=plus(Y,times(v,j))
    for W in space:
       X=plus(Y,W)
       masks[X[0] if X else None]|=1<<i
 rmask={}
 for r in range(p+1):
    x=2*d*r%p
    if r==p:T=None
    elif x*(x*x+a)%p not in sq:continue
    else:T=times((x,sq[x*(x*x+a)%p][0]),n)
    rmask[r]=masks[T[0]if T else None]
 # Positive controls. Test each parity on an exact point and reduce it.
 for i,c in enumerate(product(range(2),*(range(depth) for j in V))):
    R=aq(A,(Q(0),Q(0)),4*d*d)if c[0]else A
    for j,v in zip(c[1:],B):R=aq(R,mq(v,j,4*d*d),4*d*d)
    r=R[0]/(2*d)
    square(r/d);square((1+r*r)/2)
    assert rmask[red(r,p)]>>i&1
    global controls
    controls+=1
 return rmask
def lookup(d,i,p,depth):
 T=direct(d,p)[i]
 if d not in witness or d%p==0:return {r:-1 for r in T}
 M=table(d,p,depth)
 return {r:M[r]for r in T}
def test(D,I,depth,qs,verify=directed):
 B=[-1]*7

 allp={p:[lookup(d,i,p,depth)for d,i in zip(D,I)]for p in qs}
 changed=True
 while changed:
    changed=False
    for p,T in allp.items():
       U=tuple(frozenset(r for r,v in t.items() if v&b) for b,t in zip(B,T))
       if not verify(p,U):return True
       for j,(d,t,b) in enumerate(zip(D,T,B)):
          if d not in witness or d%p==0:continue
          subset=0
          for mask in set(t.values()):
             if not mask&b:continue
             V=frozenset(r for r in U[j]if t[r]==mask)
             if verify(p,U[:j]+(V,)+U[j+1:]):subset|=mask
          if b!=(subset&b):
             B[j]=b&subset;changed=True
             if not B[j]:return True
 return False
controls=0
if __name__=='__main__':
 cases=[]
 for l in open(w/'interval.log'):
  if not l.startswith("live"):continue
  A=ast.literal_eval(l[l.index('('):l.index(')')+1]);v=ast.literal_eval(l[l.index('['):])
  for h,t in v:
     D=tuple(A[i-1]for i in h);I=tuple(t[i-1]for i in h)
     cases.append((D,I))
 assert len(cases)==6
 sets={1956689:[13,37,47],2109583:[5,47],2464633:[31],2504239:[7,113]}
 assert set(sets)=={max(d)for d,i in cases}
 for D,I in cases:
  P=sets[max(D)]
  assert test(D,I,2,P)
  assert all(not test(D,I,2,[p for p in P if p!=q])for q in P)
  print('excluded',D,I,'by',P)
 print('CLOSED',len(cases),'orientations. Positive controls',controls)
