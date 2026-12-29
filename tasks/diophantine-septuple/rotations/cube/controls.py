from descent import *
import json
from boost import improved,witness as boost_witness,index,target
from bounded import directed,planes,squarefree,star
from tunnell import coefficients
P=[[(int(t.split(':')[0]),Q(t.split(':')[1])) for t in s.split()]for s in open('controls-data')]
M=dict(x for p in P for x in p)
witness={int(d):[tuple(map(Q,t))for t in V] for d,V in json.load(open('controls-data.json')).items()}
assert len(P)==21 and len(M)==83
def addq(P,T,d):
    if P is None:return T
    if T is None:return P
    x,y=P;u,v=T
    if x==u and y==-v:return None
    slope=(3*x*x-d*d)/(2*y) if x==u else (y-v)/(x-u)
    z=slope**2-x-u
    return z,slope*(x-z)-y
def sqrtq(x):
    s=Q(isqrt(x.numerator),isqrt(x.denominator));assert s*s==x
    return s
checks=poles=nontrivial=exceptional=0
def same(x,y):
    v=x*y
    return v>0 and isqrt(v)**2==v
def point(D,v):
    global exceptional
    n,m=v.numerator,v.denominator
    h=isqrt((n*n+m*m)//2);g=isqrt(n*m//D)
    assert 2*h*h==n*n+m*m and D*g*g==n*m
    a,b,c,d=constants(D)
    X,Y,Z,W=h,(n-m)//2,(n+m)//2,g
    assert X*X==Y*Y+Z*Z and Z*Z-Y*Y==D*W*W
    out=[]
    orient=[]
    for i,j,k in product((-1,1),repeat=3):
        A=2*b*k*Z-a*i*X
        B=c*i*X-2*d*j*Y
        if A==D*W or B==D*W:exceptional+=1
        def tan(y):return y-D*W or 2*(y+D*W)
        A=tan(A)*(k*Z-j*Y)
        B=tan(B)*(k*Z-j*Y)
        for p in (2,)+factors(D):
            assert pair(A,B,p) in bad(D,p),(D,p,v,i,j,k,pair(A,B,p),bad(D,p))
        matches=[h0 for h0,(r,s) in enumerate(classes(D))
                 if any(same(A,t) and same(B,l) for t,l in sym(r,s,D))]
        assert len(matches)==1,(D,v,A,B,matches)
        out+=matches
        if j==k and B>0 and sc(A,2)<8:
            h0,=matches
            r,s=classes(D)[h0]
            assert same(B,s)
            e,=[e for e in (0,1) if same(A,r*D**e)]
            orient.append(2*h0+e)
    assert len(orient)==1
    assert len(set(out))==1
    return orient[0]
def example(D,P0,points):
    global checks,poles,nontrivial
    for T in [None,P0]+points:
        X,Y=addq(P0,addq(T,T,D),D)
        v=(X+Y/sqrtq(X))/D
        assert Y*Y==X*(X*X-D*D) and v>0
        sqrtq((1+v*v)/2);sqrtq(v/D)
        if X!=P0[0]:nontrivial+=1
        i=point(D,v)
        for p in (2,)+tuple(primes(257))+tuple(l for l in factors(D) if l>257 and l<=10000):
            mod=64 if p==2 else p
            A=improved(D,p) if target.get(D)==p else direct(D,p)
            for k,w in enumerate((v,1/v)):
                r=w.numerator*pow(w.denominator,-1,mod)%mod if w.denominator%p else mod
                if r in (0,mod):poles+=1
                assert r in A[i^k],(D,p,T,i,k,r)
                checks+=1
for D,q in M.items():
    n,m=q.numerator,q.denominator
    h=isqrt((n*n+m*m)//2);g=isqrt(n*m//D)
    P0=Q(h*h,g*g),Q(h*(n*n-m*m),2*g**3)
    example(D,P0,witness[D])
for D,G in boost_witness.items():
    t=index(D)
    P0=None
    for j,U in enumerate([(Q(0),Q(0)),(Q(D),Q(0))]+G):
        if (t>>j)&1:P0=addq(P0,U,D)
    example(D,P0,G)
print("CONTROL_OK",checks,"nontrivial",nontrivial,"zero_or_pole",poles,'zero_tangents',exceptional)
# Check projective multiplication on actual products, including cancellations.
count=0
for q in [5,7,17,31]:
    for x,y,z in product(range(-3,4),repeat=3):
        a,b,c=Q(2)*Q(q)**x,Q(3)*Q(q)**y,Q(4)*Q(q)**z
        T=tuple(frozenset([w.numerator*pow(w.denominator,-1,q)%q if w.denominator%q else q]) for w in [a,b,c,a*b,a*c,b*c,a*b*c])
        assert directed(q,T)
        count+=1
print('MULTIPLICATION_OK',count)
# Direct ternary counts on a short interval.
coef=coefficients(10000)
for n in range(1,10001,8):
    total=0
    for z in range(isqrt(n//8)+1):
        m=n-8*z*z
        for x in range(isqrt(m//2)+1):
            t=m-2*x*x
            if isqrt(t)**2==t:total+=(-1)**z*(1+(z!=0))*(1+(x!=0))*(1+(t!=0))
    assert coef(n)==total
print('TUNNELL_OK',len(range(1,10001,8)))
# Compare an unrestricted basis search with pruning by the largest prime.
H=7000
S=squarefree(H)
W=set()
for a,b in combinations(sorted(S),2):
    c=star(a,b)
    if c not in S:continue
    for d in S:
        e,f,k=star(a,d),star(b,d),star(c,d)
        if all(x in S for x in (e,f,k)):W.add(frozenset((a,b,c,d,e,f,k)))
P=planes(H)
assert len(P)==len(W) and W=={frozenset(s) for s in P}
print('FANO_OK',H,len(P))
