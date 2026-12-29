"""Check the rotation representatives and the finite support sieve on true edges."""
from final19 import sq,Q,angles,squarefree
from enumerate19 import *
from math import gcd
from itertools import combinations
from collections import defaultdict
from laws import solve,system,reduce_rows,witness,small_primes
def spin1(c):
 return 1 if c==-1 else 2*(1+c)
def sgn(A,H):
 # Both numbers have the same norm. Is their quotient a square on the rational circle?
 c=(A[0]*H[0]+A[1]*H[1])/norm(A)
 return sq(spin1(c))
def support():
 by=defaultdict(list)
 for H in reps():by[norm(H)].append(H)
 V={};C=Counter()
 for a in range(-65,66):
    for b in range(1,66):
       if gcd(a,b)!=1 or not a:continue
       x=Q(a,b);n=1+x*x;D=1
       for p in P:
          e=valuation(a*a+b*b,p)[0]-2*valuation(b,p)[0]
          D*=p**(e%4)
       if not sq(n/D):continue
       t=Q(isqrt((n/D).numerator),isqrt((n/D).denominator))
       if not sq(t):continue
       A=(1/t,x/t)
       assert norm(A)==D
       H,=[H for H in by[D] if sgn(A,H)]
       assert local(H) and tn(D) and D!=1
       V[x]=H
 for x,y in combinations(V,2):
    if not sq(1+x*y):continue
    D=red(norm(V[x])*norm(V[y]))
    assert D!=1 and local(mul(V[x],conj(V[y])))
    assert 1+x*y==0 or tn(D)
    C['zero'if 1+x*y==0 else 'nonzero']+=1
 assert C['zero'] and C['nonzero']
 print('finite support',len(V),'vertices',C)
def obstruction():
 D=(26,106,145)
 for i,j,x,y in [(0,1,Q(1,5),Q(-9,5)),(0,2,Q(5),Q(8,9)),(1,2,Q(5,9),Q(8,9))]:
    assert sq((1+x*x)/D[i]) and sq((1+y*y)/D[j]) and sq(1+x*y)
    assert solve([D[i],D[j]])
 assert not solve(D,twos=False)
 print('impossible triple',witness(D))
 F=Path('../local/upto61.txt').read_text().splitlines()
 assert len(F)==4078
 assert all(not solve(list(map(int,L.split())),twos=False)for L in F)
 print('inconsistent without extra dyadic equations',len(F))
if __name__=='__main__':support();obstruction()
