"""Exact checks for the mixed cubic maps and the conditional rank tests."""
from certificates import DATA, constants, factors, chi, mod
from fractions import Fraction
from math import isqrt
from sympy import symbols, expand


def maps():
    A, u, z = symbols("A u z")
    k = 1+A
    N, m2 = k+u, A+u  # u=M^2
    K, L = 4*k*u, -4*A*k
    R, H = u-k, N-L
    X = N*(N-z)
    Z = A*X
    assert expand(N*H-R**2-4*k**2*m2) == 0
    assert expand(N*k*m2-A*R**2-u*H) == 0
    assert expand(X*(X-R**2)*(X-N*H)-N**2*(N-z)*(N*z-K)*(z-L)) == 0
    assert expand(Z*(Z-A*R**2)*(Z-N*k*m2)-(N*A)**2*(N-z)*(N*z-K)*(A*z+u)) == 0
    t = symbols("t")
    w = A*(t-k)**2/t
    rhs = t*(t**2+(u/A**2-2*k)*t+k**2)
    assert expand(A**6*(t*t-k*k)**2*rhs/t**4-A*w*(A*w+4*k*A**2)*(A*w+u)) == 0
    print("Both mixed cubics, root differences and isogeny passed.")


def test(a, b):
    for p in range(5,500,2):
        if next(factors(p)) != p or (a.denominator*b.denominator) % p == 0:
            continue
        x,y = mod(a,p), mod(b,p)
        if x*y*(x-y) % p == 0:
            continue
        count = p+1+sum(chi(t*(t-x)*(t-y),p) for t in range(p))
        if count % 3:
            return p,count
    raise AssertionError("no witness")


def square(r):
    n = r.numerator*r.denominator
    return n >= 0 and isqrt(n)**2 == n


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    maps()
    for l,j,w,h,*_ in DATA:
        A,B,C,k,N,K,_ = constants(l,j,w,h)
        M2 = N-k
        r = Fraction(h,w)
        M = Fraction(isqrt(M2.numerator), isqrt(M2.denominator))
        assert M*M == M2
        print("square flags", [square(x) for x in (N,N+4*A*k,N*(N+4*A*k))])
        print("mixed II",test(A*(M2-k)**2,N*k*(N-1)))
        for s in (-1,1):
            print("E",s,test(-A*(r+s*M)**4,N*(2*A*r-s*M)**2))
