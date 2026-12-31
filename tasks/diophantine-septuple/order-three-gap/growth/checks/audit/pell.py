"""Small rational projection test and a polynomial norm obstruction to a tangent lift."""
from sage.all import ZZ,QQ,GF,Zmod,PolynomialRing
import json
if not __debug__: raise RuntimeError("Enable assertions")
T=PolynomialRing(QQ,'x')
x=T.gen()
def norm_test(f,p,n):
    assert f.degree()==16 and f.is_monic() and f.discriminant()%p
    F=f.change_ring(GF(p))
    X=F.parent().gen()
    a=X**8
    for i in range(1,9):
        a+=((F-a*a)[16-i]/2)*X**(8-i)
    u=0
    v=F.parent()(1)
    b=a
    L=[b]
    deg=8
    while deg<=n:
        u=b*v-u
        v,rem=(F-u*u).quo_rem(v)
        assert not rem and v
        if not v.degree():break
        b=(a+u)//v
        deg+=b.degree()
        L.append(b)
    assert deg==n
    def block(lo,hi):
        if hi-lo==1:return L[lo],1,1,0
        m=(lo+hi)//2
        a,b,c,d=block(lo,m)
        e,f,g,h=block(m,hi)
        return a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h
    A,_,B,_=block(0,len(L))
    assert A.degree()==n and B.degree()==n-8
    c=A*A-F*B*B
    assert c.degree()==0
    R=PolynomialRing(Zmod(p*p),'x')
    def lift(g):return R([int(z)for z in g.list()])
    norm=lift(A)**2-R(f)*lift(B)**2-lift(c)
    assert all(int(z)%p==0 for z in norm)
    defect=F.parent()([int(z)//p for z in norm.list()])
    residue=(A*defect)%(F*B)
    top=list(map(int,[residue[k] for k in range(n+2,n+8)]))
    print("p n c, coefficients n+2 through n+7",p,n,c,top,flush=True)
    assert any(top)
for j in [9,-9]:
    fs=json.load(open('data'+str(j)+'.json'))['forms']
    assert [i for i,f in enumerate(fs) if len(f)==17]==[2,3,4]
    for f in map(T,fs[2:5]):
        F=T(sum(c*(x*x+1)**k*(2*x)**(16-k) for k,c in enumerate(f)))
        assert F.degree()==32 and F.is_irreducible()
    orders=[228076,18045,112646] if j==9 else [4242,3401,796]
    for f,n in zip(fs[2:5],orders):
        norm_test(T(f),5 if j==9 else 3,n)
print('PASS')
