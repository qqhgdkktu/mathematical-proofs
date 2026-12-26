"""Finite two-word test at t=1/sqrt(2), over Z[sqrt(2)][s]."""
from math import comb
from flint import fmpz_poly as Poly
import sys
if not __debug__:raise RuntimeError("Enable assertions")
class Q:
    def __init__(self,a,b=0):
        self.a,self.b=Poly(a),Poly(b)
    def __add__(self,y):
        if not isinstance(y,Q):y=Q(y)
        return Q(self.a+y.a,self.b+y.b)
    __radd__=__add__
    def __neg__(self):return Q(-self.a,-self.b)
    def __sub__(self,y):return self+(-y)
    def __rsub__(self,y):return -self+y
    def __mul__(self,y):
        if not isinstance(y,Q):y=Q(y)
        return Q(self.a*y.a+2*self.b*y.b,self.a*y.b+self.b*y.a)
    __rmul__=__mul__
    def __pow__(self,n):
        if n==0:return Q(1)
        if n==1:return self
        h=self**(n//2)
        return h*h if n%2==0 else h*h*self
    def signs(self):
        def sign(a,b):
            if a==0 and b==0:return 0
            x=a if a*a>2*b*b else b
            return 1 if x>0 else -1
        return [sign(self.a[i],self.b[i]) for i in range(max(self.a.degree(),self.b.degree())+1)]
h,k,t=Q(2,-1),Q(2,1),Q(0,2) # 4 times true values
s=Q([0,1])
def check(n,m,L=0):
    a=[k**(n-i)*h**i for i in range(n+1)]
    d=[x+s*y for x,y in zip(a,a[::-1])]
    j=t**n
    x=t**m*k**(n-m);y=t**(n-m)*k**m
    v=t**(n-m)*h**m;w=t**m*h**(n-m)
    def pair(i,x,y,c,b):
        l=d[0]+d[i];r=d[n]+d[i]
        return c*x*x*r+b*y*y*l-2*s*x*y*j,l*r-s*j*j
    T=[pair(m,x,y,1,s),pair(n-m,v,w,s,1)]
    for i in range(1,n-m):
        T.append((comb(n-m,i)*(t**m*k**(n-m-i)*h**i)**2,d[m+i]+d[i]))
    for i in range(1,m):
        T.append((s*comb(m,i)*(t**(n-m)*k**i*h**(m-i))**2,d[i]+d[n-m+i]))
    P=Q(4**n);R=Q(1)
    for num,den in T:
        assert min(den.signs())>0
        P=P*den-2*num*R
        R=R*den
    return (P*(1+s)**L).signs()
def endpoint(n):
    j=t**n
    a=[k**(n-i)*h**i for i in range(n+1)]
    c=(k*h)**n;A=a[0]+a[-1]
    P=4*c-j*j;R=A
    for i in range(1,n//2+1):
        den=a[i]+a[n-i]
        P=P*den+(2 if i*2==n else 4)*comb(n,i)*c*R
        R=R*den
    return P.signs()
def tail():
    from fractions import Fraction
    beta=Fraction(83,100)
    alpha=Fraction(59,100)
    # beta > 2(sqrt(2)-1), alpha > 2-sqrt(2), h > 1/7.
    assert (beta+2)**2>8 and (2-alpha)**2<2 and (2-Fraction(4,7))**2>2
    assert (alpha**2+alpha**32)/(1-beta**65)<Fraction(1,2)
    assert 1-beta**130>Fraction(1,2)
    assert 168*65*beta**64<1 and 66*beta<65
    print("PASS exact constants for n >= 65")
if __name__=="__main__":
    limit=int(sys.argv[1]) if len(sys.argv)>1 else 64
    assert limit>=2
    tail()
    for n in range(2,limit+1):
        end=endpoint(n)
        assert end==([] if n<4 else [1])
        for m in range(1,n//2+1):
            L={(3,1):97,(5,1):3}.get((n,m),0)
            seq=check(n,m,L)
            assert not seq if n==2 else seq==[int(m>1)]+[1]*(n+2+L)
        print(f"PASS n={n}, endpoint and {n//2} internal weights + reflections",flush=True)
