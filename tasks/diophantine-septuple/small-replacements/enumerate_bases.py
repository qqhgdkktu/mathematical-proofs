"""Recover all admissible order-three bases by the rational root theorem."""
from fractions import Fraction as Q
from math import gcd,isqrt,prod
from itertools import combinations
from functools import lru_cache
import sys

def H(x):
    return max(abs(x.numerator), x.denominator)

def canonical(T):
    t = tuple(sorted(T))
    return min(t, tuple(-u for u in t[::-1]))

def sq(x):
    return x>=0 and isqrt(x.numerator*x.denominator)**2==x.numerator*x.denominator

def order_three(T):
    r,s,t = [1+x*y for x,y in combinations(T,2)]
    return min(r,s,t)>0 and all(map(sq,(r,s,t))) and (r*s+r*t+s*t)**2==4*r*s*t*(r+s+t)

@lru_cache(None)
def divisors(n):
    assert n>0
    return tuple(i for i in range(1,n+1) if n%i==0)

def all_divs(a,b,m):
    return sorted({x*y*z*w for x in divisors(a) for y in divisors(b)
                   for z in divisors(m) for w in divisors(m)})

def roots(A,B,C,D,m,n):
    U,V = A*D,B*C
    # A reduced root has numerator dividing U*m^2, denominator dividing V*m^2.
    for i in all_divs(A,D,m):
        for j in all_divs(B,abs(C),m):
            if gcd(i,j)>1:
                continue
            for z in (i,-i):
                if (V*z*z-U*j*j)*m*m*(z+j)**2 == (V-U)*n*n*z*z*j*j:
                    yield Q(z,j)

def base_set(rows, bound):
    found=set()
    for line in rows:
        A,B,C,D,m,n=map(int,line.split())
        a,b,r=Q(A,B),Q(C,D),Q(m,n)
        assert 1+a*b==r*r and r>0 and a>=abs(b)>0 and a!=b
        assert max(H(a),H(b))<=bound
        for z in roots(A,B,C,D,m,n):
            assert z not in (0,-1)
            c=((r*(1+z))**2-1)/a
            if c in (0,a,b):
                continue
            T=canonical((a,b,c))
            assert order_three(T)
            found.add(T)
    return sorted(found,key=lambda T:(min(map(H,T)),T))

if __name__=='__main__':
    assert __debug__
    for T in base_set(sys.stdin,int(sys.argv[1])):
        print(*T)
