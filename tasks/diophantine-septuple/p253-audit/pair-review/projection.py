"""Independent finite-field point projection for S2529 and S1566. No Kummer forms."""
from fractions import Fraction as Q
from pathlib import Path
from math import prod,isqrt
from itertools import product
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'fullcurve'))
from pade import multiply as mul, subtract as sub, divide, norm_direction
from verify import group_order

if not __debug__: raise RuntimeError("Enable assertions")
X=tuple(map(Q,'-1944/425 -289/72 -23674/10625 -22321/45000 175/1224 296/1377'.split()))
def red(t,q):
    return t.numerator*pow(t.denominator,-1,q)%q
def root(z):
    a=Q(isqrt(z.numerator),isqrt(z.denominator)); assert a*a==z;return a
def xgcd(a,b,q):
    m,n,c,d=[1],[0],[0],[1]
    while b!=[0]:
        h,r=divide(a,b,q)
        a,b=b,r
        m,n=n,sub(m,mul(h,n,q),q)
        c,d=d,sub(c,mul(h,d,q),q)
    z=[pow(a[-1],-1,q)]
    return [mul(t,z,q) for t in (a,m,c)]
def poly(S,q):
    h=[1]
    for t in S:h=mul(h,[1,red(t,q)],q)
    return h
def add(D,E,F,q):
    u,v=D;w,h=E
    def quotient(a,b):
        x,r=divide(a,b,q);assert r==[0];return x
    def M(a,b):return mul(a,b,q)
    def S(a,b):return sub(a,b,q)
    def A(a,b):return S(a,M(b,[-1]))
    def rem(a,b):return divide(a,b,q)[1]
    d,a,b=xgcd(u,w,q)
    g,j,k=xgcd(d,A(v,h),q)
    U=quotient(M(u,w),M(g,g))
    W=A(M(j,A(M(M(a,u),h),M(M(b,w),v))), M(k,A(F,M(v,h))))
    V=rem(quotient(W,g),U)
    while len(U)>3:
        U=quotient(S(F,M(V,V)),U)
        U=M(U,[pow(U[-1],-1,q)])
        V=rem(M([-1],V),U)
    assert rem(S(F,M(V,V)),U)==[0]
    return U,V
O=([1],[0])
def multiple(D,n,F,q):
    r=O
    for bit in bin(n)[2:]:
        r=add(r,r,F,q)
        if bit=='1':r=add(r,D,F,q)
    return r
def point(S,x,q):
    return ([(-red(x,q))%q,1],[red(root(prod(1+x*t for t in S)),q)])
def cls(D):
    u,v=D
    return tuple(u),tuple(v)
def line(S,t,p):
    F=poly(S,p)
    D=point(S,t,p); E=D;n=1
    while E!=O:
        n+=1; E=add(E,D,F,p)
        assert n<10000
    assert n%p
    f=poly([x/(1+x*t) for x in S],p*p)
    (u,v),_,_=norm_direction(f,p,n)
    scale=root(prod(1+x*t for x in S))*n
    return red(u/scale,p),red((u*t+v)/scale,p),n
def allowed(q):
    R={z*z%q for z in range(q)}
    T=list(map(lambda t:red(t,q),X));assert all(T)
    L=[x for x in range(q) if all((t*x+1)%q in R for t in T)]
    if len({t in R for t in T})==1:L.append(None)
    return L
def count(S,q):
    roots=[-pow(red(z,q),-1,q)%q for z in S]
    assert len(set(roots))==5 and all(roots)
    squares={x*x%q for x in range(1,q)}
    n=6+2*sum(prod(1+red(t,q)*x for t in S)%q in squares for x in range(q))
    return group_order(roots,q,n)
def project(S,t,p,q,r,s,remaining):
    N=count(S,q);assert N%p==0
    F=poly(S,q)
    def proj(D):return multiple(D,N//p,F,q)
    A=proj(point(S,0,q));B=proj(point(S,t,q))
    assert multiple(A,p,F,q)==multiple(B,p,F,q)==O
    H=add(multiple(A,r,F,q),multiple(B,s,F,q),F,q)
    images=set()
    ys={i*i%q:i for i in range(q)}
    for x in allowed(q):
        if x is None:
            images.add(cls(O));continue
        y=ys[prod(1+red(a,q)*x for a in S)%q]
        for z in [y,-y%q]:
            images.add(cls(proj(([(-x)%q,1],[z]))))
    Y=A
    survive=set()
    for k in range(p):
        if k in remaining and cls(Y) in images:survive.add(k)
        Y=add(Y,H,F,q)
    assert Y==A and 0 in survive
    print('sieve',p,q,N,len(remaining),'->',len(survive),sorted(survive),flush=True)
    return survive
def second():
    global X
    X=tuple(map(Q,'-2695/192 -512/105 -265/84 -6419/6000 -6831/56000 9/140'.split()))
    print("S1566")
    assert allowed(59)==[0] and allowed(47)==[0,43]
    for p,runs in [(59,((619,1021,1483,2113,2731),(47,))),(47,((181,569),()))]:
        remaining=set(range(p))
        for i,qs in zip([4,5],runs):
            S=list(X);t=S.pop(i)
            a,b,n=line(S,Q(0),p);c,d,m=line(S,t,p)
            N=count(S,p)
            assert N%p and N%n==0 and N%m==0
            det=(a*d-b*c)%p
            r=d*pow(det,-1,p)%p;s=-b*pow(det,-1,p)%p
            print('log',p,'omit',i+1,'orders',n,m,'vectors',(a,b),(c,d),'det',det,'inverse',(r,s),flush=True)
            for q in qs:remaining=project(S,t,p,q,r,s,remaining)
            if p==59 and i==5:
                assert remaining=={0}
                q=47;F=poly(S,q);N=count(S,q)
                A=multiple(point(S,0,q),N//p,F,q)
                x=43
                ys=[y for y in range(q) if (y*y-prod(1+red(u,q)*x for u in S))%q==0]
                assert ys==[16,31]
                for y in ys:
                    C=multiple(([q-x,1],[y]),N//p,F,q)
                    print('47 singled out',x,y,A,C)
                    assert A[0]!=C[0]
        assert remaining=={0}
    options={2:['0','3','190/63','22/7','214/63'],3:['-24/119','0'],5:['0','1','2'],17:['-1','0']}
    vals=list(product(*(tuple(map(Q,v)) for v in options.values())))
    assert len(vals)==60
    for p in (59,47):
        vals=[z for z in vals if sum((1-q**(p-1))//p*red(x,p) for x,q in zip(z,options))%p==0]
        print('filter',p,[list(map(str,z)) for z in vals])
    assert vals==[(0,0,0,0)]

def main():
    print('S2529')
    for p,runs in [(43,((181,419,839),())),(127,((139,257),())),(199,((1171,2389),(197,)))]:
        assert allowed(p)==[0]
        remaining=set(range(p))
        for i,qs in zip([3,5],runs):
            S=list(X);t=S.pop(i)
            a,b,n=line(S,Q(0),p);c,d,m=line(S,t,p)
            N=count(S,p)
            assert N%p and N%n==0 and N%m==0
            det=(a*d-b*c)%p
            r=d*pow(det,-1,p)%p;s=-b*pow(det,-1,p)%p
            print('log',p,'omit',i+1,'orders',n,m,'vectors',(a,b),(c,d),'det',det,'inverse',(r,s),flush=True)
            for q in qs:remaining=project(S,t,p,q,r,s,remaining)
        assert remaining=={0}
    options={2:['-6/5','0','7/5','17/5'],5:['0','1','2'],11:['-1','0','4/3'],17:['-2/3','0']}
    vals=list(product(*(tuple(map(Q,v)) for v in options.values())))
    assert len(vals)==72
    for p in (43,127):
        vals=[z for z in vals if sum((1-q**(p-1))//p*red(x,p) for x,q in zip(z,options))%p==0]
        print('filter',p,[list(map(str,z)) for z in vals])
    assert vals==[(0,0,0,0)]
if __name__=='__main__':
    main()
    second()
