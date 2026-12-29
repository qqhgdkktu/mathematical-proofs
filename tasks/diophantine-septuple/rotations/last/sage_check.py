"""Optional independent check of arithmetic with SageMath, no call into last.py."""
from sage.all import QQ,EllipticCurve,GF
from itertools import product
for d,q,t,x,y,need in (
    (7721,31,67156852,QQ(-2215139647)/355216,QQ(76111044067233)/211708736,{2,16}),
    (64001,257,84675332,QQ(30661041152)/20449,QQ(5363945394227616)/2924207,{15,120})):
    E=EllipticCurve(QQ,[-d*d,0])
    V=EllipticCurve(QQ,[4*d*d,0])
    A=V(164738,t)
    s=QQ(164738)
    L=E((s*s+4*d*d)/(4*s),t*(s*s-4*d*d)/(8*s*s))
    G=E(x,y)
    H=V((x*x-d*d)/x, y*(x*x+d*d)/(x*x))
    X,Y=L[0],L[1]
    assert V((X*X-d*d)/X,Y*(X*X+d*d)/(X*X))==2*A
    assert (X*X-d*d)/X==Y**2/X**2
    assert not (X-d)==0 and X.is_square() and ((X-d)/2).is_square()
    for p,want in [(5,{1}),(q,need)]:
        K=GF(p)
        W=EllipticCurve(K,[4*d*d,0])
        U,B,T=W(A),W(H),W(0,0)
        assert W.cardinality() in (8,32,256)
        assert 4*U==0 and 8*B==0
        pool={int(R[0]/K(2*d)) if R else p for m,n,e in product((1,3),range(1,8,2),range(2))
              for R in [m*U+n*B+e*T]}
        assert pool==want
        if p==5:assert {int((m*U+n*B+e*T)[0]/K(2*d)) for m,n,e in product((1,3),range(0,8,2),range(2))}=={4}
        print('SAGE_OK',d,p,W.cardinality(),sorted(pool))
