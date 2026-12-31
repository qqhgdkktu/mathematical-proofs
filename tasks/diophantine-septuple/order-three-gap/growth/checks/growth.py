"""Adapted from Paper 309 lattice.py. Exact enumeration over Q(A) by the chord law. SageMath 10.10, Python syntax."""
from sage.all import QQ, PolynomialRing
from functools import lru_cache
from collections import Counter
from math import isqrt
if not __debug__:
    raise RuntimeError("Enable assertions")
R=PolynomialRing(QQ,'A')
K=R.fraction_field()
a=K.gen()
k=a*a-1
h=k+2
u=(k-4)*h
v=k*(2-k)

def point(sign):
    z=a+2*sign
    return (k*h*z*z,k*h*z*(a*a+2*sign*a-1)*(a+sign)**2)

def add(P,Q):
    if not P:return Q
    if not Q:return P
    x,y=P
    r,t=Q
    if x==r:
        if y==-t:return None
        L=(3*x*x-2*(u+v)*x+u*v)/(2*y)
    else:L=(t-y)/(r-x)
    z=L**2+u+v-x-r
    return z,L*(x-z)-y

def neg(P):return (P[0],-P[1])

@lru_cache(None)
def mul(n,P):
    if n==0:return None
    if n<0:return neg(mul(-n,P))
    if n==1:return P
    Q=mul(n//2,P)
    return add(add(Q,Q),P if n%2 else None)

r=point(-1)
s=point(1)
def oddpart(poly):
    res=R(1)
    for f,m in poly.squarefree_decomposition():
        if m%2:res*=f
    assert res.gcd(res.derivative()).degree()==0
    return res

def height(P):
    x,y=P
    assert y*y==x*(x-u)*(x-v)
    num,den=x.numerator(),x.denominator()
    twice=max(num.degree()-4,den.degree())
    count=sum(f.degree() for f in [num.gcd(u.numerator()),num.gcd(v.numerator()),
        (x-u).numerator().gcd((u-v).numerator())])
    return 4+twice-QQ(count)/2

def scan():
    assert height(r)==height(s)==4 and height(add(r,s))==height(add(r,neg(s)))==8
    assert add(r,s)[0]==(a**4-4*a*a+1)**2/(4*a*a)
    bound=(698+61)//6
    assert bound==126
    ids=range(-isqrt(bound),isqrt(bound)+1)
    records=[]
    for i in ids:
        for j in ids:
            if (i+j)%2==0 or i<0 or (i==0 and j<0) or i*i+j*j>bound:continue
            P=add(mul(i,r),mul(j,s))
            assert height(P)==4*(i*i+j*j)
            x,y=P
            b=x/(k*h)
            F=k*(b-1)+4
            G=h*(b+1)-4
            assert all(L and L.is_square() for L in (b,F,G))
            d=2*(i*i+j*j)-1
            assert max(b.numerator().degree(),b.denominator().degree())==2*d
            J=k*(b-1)*(b-(a-2)**2)*(b-(a+2)**2)
            if not J:
                assert d==1
                records.append((i,j,d,0,-1))
                continue
            J0=oddpart(J.numerator())*oddpart(J.denominator())
            e=int(J0.degree())
            branches=e+e%2
            records.append((i,j,d,branches,branches//2-1))
            if (i,j)==(1,2):
                assert b(4)==QQ(675058)**2/QQ(550271)**2
                assert 1<b(4)<4 and J(4)>0 and not J(4).is_square()
                assert branches==52
                print('B for (1,2), up to sign:',b.sqrt())
                print('A=4: b, F, G, J',b(4),F(4),G(4),J(4))
    print('m n d branches genus (-1 denotes J=0)')
    for row in records:print(*row)
    assert all(6*(m*m+n*n)-61<=g<=6*(m*m+n*n)-3 for m,n,_,_,g in records if g>=0)
    print("Nondegenerate min cases",sorted(set((m*m+n*n,g) for m,n,_,_,g in records if 1<m*m+n*n<=14)))
    print("Deficits by norm",sorted(set((m*m+n*n,6*(m*m+n*n)-g) for m,n,_,_,g in records if g>=0)))
    assert sum(v[4]<0 for v in records)==2
    assert min(v[4] for v in records if v[4]>=0)==25
    def rep(i,j):
        m,n=sorted([abs(i),abs(j)])
        return (m,-n if i*j<0 else n)
    targets={(0,3),(0,5),(0,7)}|{(i,s*j) for i,j in [(1,2),(1,4),(1,6),(1,8),(2,3),(2,5),(2,7),(3,4),(3,6),(4,5),(5,6)]for s in [-1,1]}
    assert {rep(i,j) for i,j,d,n,g in records if 0<=g<=386}==targets
    assert {rep(i,j) for i,j,d,n,g in records if g==387}=={(4,7),(4,-7)}
    assert min(g for i,j,d,n,g in records if g>387)==435
    assert {rep(i,j) for i,j,d,n,g in records if g==435}=={(3,8),(3,-8)}
    from joint import NEXT,NEG,QUART,OCT,TEN,FRONT
    todo=[rep(i,j) for i,j,d,n,g in records if 387<=g<699]
    assert set(todo)==set(NEXT+NEG+QUART+OCT+TEN+[(6,7),(6,-7),(7,8),(7,-8)])
    assert all(todo.count(e)==2 for e in todo)
    assert {rep(i,j) for i,j,d,n,g in records if g==602}==set(TEN)
    assert {rep(i,j) for i,j,d,n,g in records if g==699}==set(FRONT)
    print("New range",len(todo),"sections",len(set(todo)),"representatives",sorted(set(todo)))
    print('nonzero covers below 387',sum(0<=row[-1]<387 for row in records))
    print('counts:',sorted(Counter(v[4] for v in records).items()))
    print('PASS')
if __name__=='__main__':scan()
