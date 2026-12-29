#!/usr/bin/env python3
"""Exact controls on rational faces for the joint rank arguments."""

from fractions import Fraction as Q
from itertools import combinations
from math import gcd, isqrt, prod


def root(x):
    y = Q(isqrt(x.numerator), isqrt(x.denominator))
    assert y * y == x
    return y


def square(x):
    return x >= 0 and isqrt(x.numerator * x.denominator) ** 2 == x.numerator * x.denominator


def conic(x):
    return x > 0 and square((1 + x * x) / 2)


def sign(x):
    assert x.numerator % 2 and x.denominator % 2
    return x if (x.numerator - x.denominator) % 4 == 0 else -x


def cancellation(x, y):
    return gcd(x.numerator, y.denominator) * gcd(x.denominator, y.numerator)


def linear(z, s, t):
    return 2 * (sign(root((z*z+s*s)/2)) + sign(root((z*z+t*t)/2)))


def kummer(z, s, t, r):
    return linear(z, s, r) * linear(z, t, r)


def paired(z, p, s, t, r):
    return kummer(z, s, t, r) * kummer(p/z, p/s, p/t, p/r)


def verify_row(z, p, scales):
    s, t, r = scales
    k = tuple(2 * sign(root((z*z+w*w)/2)) for w in scales)
    sums = [x+y for x, y in combinations(k, 2)]
    y = prod(sums)
    x = linear(z, s, t)*linear(z, s, r) - 2*s*s
    roots = [2*w*w for w in scales]
    diffs = [x+v for v in roots]
    assert prod(diffs) == y*y
    tangent = sum(a*b for a, b in combinations(diffs, 2))/(2*y)
    assert tangent == sum(k)
    assert tangent*tangent - sum(roots) - 2*x == 2*z*z
    for i in range(3):
        s, t, r = scales[i:] + scales[:i]
        value = paired(z, p, s, t, r) * paired(Q(1), p, s, t, r)
        value *= cancellation(s, 1/z) * cancellation(t, 1/z)
        assert square(abs(value)) and value != 0


def add(P, Q0, coefficients):
    a, b, c = coefficients
    x, y = P
    u, v = Q0
    assert y*y == x**3+a*x*x+b*x+c
    assert v*v == u**3+a*u*u+b*u+c
    if x == u:
        assert y == v and y
        slope = (3*x*x+2*a*x+b)/(2*y)
    else:
        slope = (y-v)/(x-u)
    t = slope*slope-a-x-u
    return t, slope*(x-t)-y


def subtract(P, Q0, model):
    return add(P, (Q0[0], -Q0[1]), model)


def v2(x):
    def order(n):
        return (n & -n).bit_length() - 1
    assert x
    return order(abs(x.numerator)) - order(x.denominator)


def quartic(a, b):
    p = a*b
    K, L, M = (a*a-1)*(b*b-1), a*(b*b-1), b*(a*a-1)
    N = K*(p*p-1)
    H = sign(root((1+a*a)*(1+b*b)*(1+p*p)/8))
    P = (K, N)
    Q0 = (K*(1+p*p)/2, N*H)
    T = (p*K, p*K*(L+M))
    model = (L*L+M*M, L*L*M*M, 0)
    assert add(T, T, model) == (0, 0)
    x = subtract(P, T, model)[0]
    assert x == p*(1+a)**2*(1+b)**2 and v2(x) == 4
    assert v2(subtract(P, Q0, model)[0]) == 4
    assert v2(subtract(Q0, T, model)[0]) <= 2


def run():
    assert __debug__, "run without Python optimization flags"
    model = (Q(50), Q(49), Q(0))
    P = (Q(1), Q(10))
    even = add(P, P, model)
    assert even[0] == Q(144, 25)
    odd = P
    samples = []
    for _ in range(6):
        odd = add(odd, even, model)
        m = root(odd[0])
        assert conic(m) and conic(7/m)
        samples.append(m)
    r, n = samples[:2]
    assert (r, n) == (Q(1081,119), Q(150925559,27174841))
    assert gcd(n.numerator*n.denominator, 7*r.numerator*r.denominator) == 1
    assert not conic(r/n) and not conic(r*n/7)
    faces = rows = 0
    for m in samples:
        triple = (m, 7/m, Q(1,7))
        for a, b in combinations(triple, 2):
            for x, y in ((a,b), (b,a), (1/a,1/b), (1/b,1/a)):
                x, y = sign(x), sign(y)
                p = x*y
                faces += 1
                quartic(x, y)
                for T, Z in [((Q(1),x,y), (p,)), ((Q(1),x,p), (p,x))]:
                    for z in Z:
                        verify_row(z, p, T)
                        rows += 1
    print("quartic faces", faces, "half doublings", rows, "paired characters", 3*rows)
    print("partial configuration at indices 3 and 5 verified")


if __name__ == "__main__":
    run()
