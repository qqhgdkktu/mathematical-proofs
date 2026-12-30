from base import *
from cypari2 import Pari
p=Pari();p.allocatemem(48*1024*1024,silent=True)
def ranks(seed,y):
 result=[]
 for label,(a,b) in lifts(seed,y):
    cv=p.ellinit([0,str(a),0,str(b),0]).ellminimalmodel()[0]
    rk=cv.ellrank()
    result.append((label,int(rk[0]),int(rk[1]),int(cv.elltors()[0])))
 return result

def check(tag,a,b,c,y):
 h=Seed(a,b,c)
 r=y/h.q
 aa,bb=h.elliptic(y)
 A,B,C=h.A
 m,k,s=h.m,h.k,h.s
 L=1+r
 X=h.q*h.q*r
 def poly(X):return L**2*(X-1)**2+4*s*r*(m-k*r)*(X-1)+4*s*s*r*L
 xs=[h.add(h.S,(-v,Q(0)))[0] for v in h.A]
 assert sum(xs)==3
 assert set([Q(0)]+[h.q*t for t in h.abc])=={0,A*B,A*C,B*C}
 assert A*B+A*C+B*C==3+2*m*k and 3+2*m*k!=4
 assert prod(1+r*t for t in xs)==bb*L
 assert poly(X)==(k*k*r*r-k*k*r-2*k*m*r-r*r-2*r-1)**2
 for j in range(3):
    assert poly(-h.A[j])==(1+h.A[j])**2*(1+r*xs[j])**2
 for i in [3,5]:
    T=h.P
    for _ in range(i-1):T=h.add(h.P,T)
    orb=h.trip(T)
    if None not in orb:
       X,U,V=[t[0] for t in orb]
       assert poly(X)==(X-1)**2*(1+r*U)*(1+r*V)
 return h
seen=set()
for fname in ['census.log','other.log']:
 total=first=hit=zero=0
 for line in open(fname):
    tag,a,b,c,y,*aux=line.split()
    a,b,c,y=map(Q,(a,b,c,y))
    assert (a,b,c,y) not in seen
    seen.add((a,b,c,y))
    h=check(tag,a,b,c,y)
    assert (y in [t[0]/h.q for t in h.trip(h.P)[1:]]) == (fname=='census.log')
    assert len(list(lifts(h,y)))==4
    total+=1
    if fname=='census.log':
        rr=ranks(h,y)
        labels=[e for e,l,u,t in rr if u==0 and t==2]
        assert ''.join(str(l)+str(u) for e,l,u,t in rr)==aux[-2]
        assert ''.join(str(t) for e,l,u,t in rr)==aux[-1]
    else:
        labels=[] if aux[0]=='-' else aux
        for e in labels:
            v,w=dict(lifts(h,y))[e]
            curve=p.ellinit([0,str(v),0,str(w),0]).ellminimalmodel()[0]
            assert curve.ellrank()[1]==0 and curve.elltors()[0]==2
    if labels:
        hit+=1
        first+=int(labels[0]=='0')
        zero+=int(any(1+v*y==0 for v in h.abc))
 print(fname,total,first,hit,zero,flush=True)
