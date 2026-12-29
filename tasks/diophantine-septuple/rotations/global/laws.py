"""An affine compatibility test for the square classes of 1+x_i^2.
D entries are positive and squarefree. Columns are indexed by split primes.
Labels of variables are stable. Each row is a bit mask with its constant in bit 0.
"""
from functools import lru_cache
from itertools import combinations
from math import isqrt,prod
from collections import Counter
if not __debug__:raise RuntimeError('Assertions required')
@lru_cache(None)
def gaussian(p):
    # p is supplied as a prime 1 mod 4. A Euclidean reduction yields p=a^2+b^2.
    assert p%4==1
    v=2
    while pow(v,(p-1)//2,p)!=p-1:v+=1
    t=pow(v,(p-1)//4,p)
    a,b=p,min(t,p-t)
    while b*b>p:a,b=b,a%b
    a=isqrt(p-b*b)
    if a%2==0:a,b=b,a
    assert a*a+b*b==p and a%2
    return a,b,(-a*pow(b,-1,p))%p
@lru_cache(None)
def small_primes(n):
    k=n
    assert n>0
    p=2;ans=[]
    while p*p<=k:
       if k%p==0:
          ans.append(p);k//=p
          assert k%p
       p+=1 if p==2 else 2
    if k>1:ans.append(k)
    return tuple(ans)
def chi(n,p):
    t=pow(n,(p-1)//2,p)
    assert t in (1,p-1)
    return int(t!=1)
@lru_cache(None)
def symbol(q,p):
    a,b,r=gaussian(p)
    if q==1:return chi(1+r,p)
    if q==p:return chi(2*a,p)
    c,d,_=gaussian(q)
    return chi(c+d*r,p)
@lru_cache(None)
def nr(q,p):return chi(q,p)
def system(D,primes=small_primes,twos=True):
    N=range(len(D))
    S=[sorted(q for q in primes(d)if q!=2)for d in D]
    for i,d in enumerate(D):assert d==prod(S[i])*(1 if d%2 else 2)
    P=sorted(set().union(*S))
    V={};E=[];M={}
    def bit(*key):
       if key not in V:V[key]=1<<(len(V)+1)
       return V[key]
    def row(f,*why):
       if f:E.append((f,why))
    O=[i for i in N if D[i]%2==0]
    if twos:
       for i,j in combinations(O,2):row(bit('u',i)^bit('u',j)^1,'odd2',i,j)
       for i in N:
          if i in O:continue
          if D[i]%8==5 or len(O)>=2:row(bit('u',i),'even2',i)
          if D[i]%8==5 and O:row(1,'incompatible2',i)
    for p in P:
       J=[j for j in N if p in S[j]]
       h=nr(2,p)
       for i,j in combinations(J,2):
          opposite=bit('root',i,p)^bit('root',j,p)
          if h:row(opposite,'same',p,i,j)
          if chi(D[i]//p,p)!=chi(D[j]//p,p):row(opposite^1,'different',p,i,j)
       for i in N:
          if i in J:
             roots=[(i,bit('root',i,p)^1)]
          else:roots=[(j,bit('root',j,p))for j in J]
          for j,y in roots:
             z=bit('u',i) if h else 0
             if D[i]%2==0:
                z^=symbol(1,p)^(y if h else 0)
             for q in S[i]:
                z^=symbol(q,p)
                if q!=p and nr(q,p):z^=bit('root',i,q)^y
             if i in J:z^=h
             if (i,p)in M:row(z^M[i,p],'split',p,i,j)
             else:M[i,p]=z
    for i in N:
       for j in N:
          z=bit('rho',i)if D[j]%2==0 else 0
          for p in S[j]:z^=M[i,p]
          row(z,'reciprocity',i,j)
    return V,E
def reduce_rows(V,E):
    piv={}
    for j,(f,reason) in enumerate(E):
       track=1<<j
       while f>1:
          r=f.bit_length()-1
          if r not in piv:piv[r]=(f,track);break
          g,h=piv[r];f^=g;track^=h
       if f==1:
          bad=[k for k in range(len(E)) if track>>k&1]
          c=0
          for k in bad:c^=E[k][0]
          assert c==1
          return False,bad
    answer=0
    for p,(x,h)in sorted(piv.items()):
       if (x&(answer|1)).bit_count()%2:answer|=1<<p
    assert not any((x&(answer|1)).bit_count()%2 for x,_ in E)
    return True,(answer,len(V)-len(piv))
def solve(D,**kwargs):return reduce_rows(*system(D,**kwargs))[0]
def check_direct(D,primes=small_primes):
    V,E=system(D,primes)
    if len(V)>20:return None
    return any(all((v&x).bit_count()%2==0 for x,_ in E)for v in range(1,1<<(len(V)+1),2))
def witness(D):
    V,E=system(D)
    good,A=reduce_rows(V,E)
    if not good:return [(E[k][1],[name for name,x in V.items() if x&E[k][0]],E[k][0]&1)for k in A]
    return None
if __name__=="__main__":
 print(witness([26,106,145]))
