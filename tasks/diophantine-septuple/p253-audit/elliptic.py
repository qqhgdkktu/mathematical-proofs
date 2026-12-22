"""Small-prime sieve on the S3892 quotient. No rank or saturation oracle."""

from math import gcd, isqrt, prod
from fractions import Fraction as F
from itertools import product, combinations

T = tuple(map(F, ("-7/6", "-15/14", "-624/847", "1680/3481", "16/21", "910/1083")))
roots = (0, 128, -3645)
A = 3517
B = -128 * 3645
G = (-3456, 48384)
P = (-1440, 70560)
R = (128, 0)


def red(x, p):
    return x.numerator * pow(x.denominator, -1, p) % p


def point(X, p):
    return tuple(t % p for t in X) if X else None


def add(X, Y, p):
    if not X:
        return Y
    if not Y:
        return X
    x, y = X
    u, v = Y
    if x == u and y != v or x == u and not y:
        return None
    a, b = (3 * x * x + 2 * A * x + B, 2 * y) if u == x else (v - y, u - x)
    h = a * pow(b, -1, p) % p if p else F(a, b)
    z = h * h - A - x - u
    t = h * (x - z) - y
    return (z % p, t % p) if p else (z, t)


def mul(X, n, p):
    if n < 0:
        return mul((X[0], -X[1] % p if p else -X[1]), -n, p)
    Z = None
    while n:
        if n & 1:
            Z = add(Z, X, p)
        X = add(X, X, p)
        n //= 2
    return Z


def vp(n, p):
    assert n
    i = 0
    while n % p == 0:
        n //= p
        i += 1
    return i


def val(x, p):
    return vp(x.numerator, p) - vp(x.denominator, p)


def primes(n):
    return [
        k for k in range(13, n + 1, 2) if all(k % i for i in range(3, isqrt(k) + 1, 2))
    ]


def test(X, q):
    if not X:
        return all(pow(red(t / 1680, q), (q - 1) // 2, q) != q - 1 for t in T)
    return all(
        pow(red(1 + t * F(X[0] + 1440, 1680), q), (q - 1) // 2, q) != q - 1 for t in T
    )


def period(p):
    g = point(G, p)
    Z = g
    for i in range(1, p + 2 + 2 * isqrt(p) + 2):
        if not Z:
            return i
        Z = add(Z, g, p)
    raise ValueError


def step(M, sub, primes):
    for p, r in primes:
        if M % r:
            continue
        sub = {
            (m, j)
            for m, j in sub
            if test(add(mul(point(G, p), m % r, p), mul(point(P, p), j % 6, p), p), p)
        }
    return sub
