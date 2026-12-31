"""Direct norm identities over F_p and first-order defects modulo p^2."""
from curves import T,x,forms,ranks,primes
from sage.all import ZZ,GF,Zmod,PolynomialRing,matrix
def liftV(f,u,v,k):
    assert (f-v*v)%u==0 and u.is_monic() and k>=1
    z=u
    for _ in range(k-1):
        v=v+z*((((f-v*v)//z)*(2*v).inverse_mod(u))%u)
        z=z*u
    assert (f-v*v)%z==0
    return z,v
def relation(f,p,u,v,bound):
 F=f.change_ring(GF(p))
 R=F.parent()
 X=R.gen()
 l=f.degree()//2
 s=X**l
 for i in range(1,l+1):
    s+=((F-s*s)[2*l-i]/2)*X**(l-i)
 h,w=R(u),R(v)
 # Continued fractions are used only to find candidates.
 # The polynomial identities below verify them independently.
 assert (F-w*w)%h==0 and F.gcd(h)==1
 m=h.degree()
 b=-w
 q=h
 parts=[]
 deg=0
 while deg<=bound:
    a=(s+b)//q
    parts.append(a)
    deg+=a.degree()
    b=a*q-b
    q,rem=(F-b*b).quo_rem(q)
    assert not rem and q
    if not q.degree():break
 if q.degree():return None
 def block(lo,hi):
    if hi-lo==1:return parts[lo],R(1),R(1),R(0)
    mid=(lo+hi)//2
    a,b,c,d=block(lo,mid);e,f,g,h=block(mid,hi)
    return a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h
 A,_,B,_=block(0,len(parts))
 a=h*A+w*B
 d=a.degree()
 assert d==B.degree()+l and a.leading_coefficient()==B.leading_coefficient()
 c=(a*a-F*B*B)//h
 assert c.degree()==0 and a*a-F*B*B==c*h and d>m
 return d,A,B,c
def test(f,p,u,v,rel):
 d,A,B,c=rel
 R=PolynomialRing(Zmod(p*p),'x')
 def lift(g):return R([int(z)for z in g.list()])
 b=lift(B); a0=lift(A.parent()(u)*A+A.parent()(v)*B); a=a0+(R(v)*b-a0)%R(u)
 assert a.degree()==d and b.degree()==d-f.degree()//2
 assert (a-R(v)*b)%R(u)==0
 e,r=(a*a-R(f)*b*b).quo_rem(R(u))
 assert not r
 norm=e-lift(c)
 assert all(int(z)%p==0 for z in norm)
 L=A.parent()
 defect=L([int(z)//p for z in norm.list()])
 aa=L(u)*A+L(v)*B
 h=(defect*B)%aa
 values=[]
 for k in range(1,f.degree()//2):
    values.append((h[d-k]-sum(aa[d-k+i]*values[i-1] for i in range(1,k)))/aa[d])
 # Independent extraction by Newton iteration for 1/sqrt(z^(2l) f(1/z)).
 n=2*d-u.degree()
 l=f.degree()//2
 assert defect.degree()<=n
 g=L(f).reverse(2*l)
 w=L(1)
 N=1
 while N<n:
    N=min(2*N,n)
    w=(w*(3-(g*w*w).truncate(N))/2).truncate(N)
 assert (w*w*g).truncate(n)==1
 w=(defect.reverse(n)*w).truncate(n)
 assert values==[w[n-l+k] for k in range(1,l)]
 return list(map(int,values))
divisors={
 9:[(x,T(1),1),(x*x-5,144*x+324,1),(x*x+1,T(36),1)],
 -9:[(x*x-3,64*x+112,5),(x*x+1,T(16),5),(x*x+2*x+2,-28*x+25,5)],
 11:[(x+1,T(4),2),(x*x-3,60*x+104,1),(x*x+1,T(12),1)],
 -11:[(x+2,T(1),6),(x*x+2*x-1,4*x+12,6)]}
def check(j):
    f=T(forms[j])
    p=primes[j]
    assert p>2 and f.discriminant()%p and f.is_monic()
    rows=[]
    for u,v,k in [(T(1),T(0),1)]+divisors[j]:
        U,V=liftV(f,u,v,k)
        assert all(z.denominator()%p for z in U.list()+V.list())
        rel=relation(f,p,U,V,113000)
        assert rel
        row=test(f,p,U,V,rel)
        print(j,p,u,v,'k',k,'d',rel[0],'c',rel[-1],'row',row,flush=True)
        rows.append(row)
    M=matrix(GF(p),rows)
    assert M[:,:-1].rank()==len(rows)==ranks[j]
    print('rank after deleting last column',M[:,:-1].rank())
if __name__=='__main__':
    for j in forms:check(j)
    print("PASS")
