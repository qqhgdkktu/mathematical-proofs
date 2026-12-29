from sage.all import QQ, GF, ZZ, EllipticCurve, prime_range, prod, Qp, vector, lcm
import itertools
from fractions import Fraction
def audit(a,b,c,orbit,primes,special):
 A=a*b;B=a*c;C=b*c
 m=a*b*c;k=1+A;N=m*m+1;K=4*k*(m*m-A)
 L,J=-4*A*k,(A-m*m)/A
 roots=vector([0,N,K/N,L,J])
 weights=vector([1,-1,N,1,A])
 assert B!=C and C!=A and B!=A and A*B*C and (B-A)*(C-A)==k*k
 assert all((u+1).is_square() for u in (A,B,C))
 assert all(x>0 for x in [(1-e)*w for e,w in zip(roots,weights)])
 bad={2}
 for i in [*weights,*(u-v for u,v in itertools.combinations(roots,2))]:
  bad.update(i.support())
 for p in sorted(bad):
  v=special.get(p,1)
  z=N+5*p**4 if v is None else v**2
  for x in [(z-e)*w for e,w in zip(roots,weights)]:
   assert x and Qp(p,prec=18)(x).is_square(),(p,z,x)
 print("bad verified",len(bad))
 n=0
 for p in prime_range(3,2000):
  if p in bad:continue
  f=GF(p)
  for v in range((p+1)//2):
   z=f(v)**2
   if all((f(w)*(z-f(e))).is_square() for e,w in zip(roots,weights)):break
  else:raise AssertionError(p)
  n+=1
 print("good verified",n)
 support={-1,*((B-A).support()),*((B-C).support())}
 for i in support:assert prod(ZZ(i).kronecker(p) for p in primes)==1
 sign=1
 for p in sorted(set(primes+[orbit])):
  f=GF(p)
  assert any(not f(x).is_square() for x in (-1,N,A))
  E=EllipticCurve(f,[0,B+C-2*A,0,k*k,0])
  U=set()
  for P in E.points():
   if P.is_zero() or not P[0] or not (P[0]*f(A)).is_square():continue
   u=P[0];z=f(A)*(u-f(k))**2/u
   if (f(N)-z).is_square() and (f(N)*z-f(K)).is_square():U.add(u)
  classes={ZZ(u+f(B-A)).kronecker(p) for u in U}
  assert len(classes)==1 and 0 not in classes
  val=classes.pop()
  if p==orbit:assert ZZ(f(B)).kronecker(p)==-val
  if p in primes:sign*=val
  print(p,sorted(U),val)
 assert sign==-1
audit(QQ(255)/2050312,-QQ(8193152)/258315,-QQ(120547)/7590,73,[109,137,197],{5:31,7:3674,11:5,23:2,337:1685,967:12})
audit(-QQ(18262840455)/8542647152,QQ(23616519680)/52002574233,-QQ(141795157)/66336720,31,[31,67,131,263],{2:2,7:None,17:3,23:None,229:2,52313:2})
