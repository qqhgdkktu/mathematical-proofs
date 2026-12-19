"""Independent audit of 103^2, 61 and 8573 via division polynomials at X=0."""

from functools import lru_cache
from math import isqrt, prod
from fractions import Fraction as Q

roots = (-2673, 972, 1100)
A, B, C = (
    -sum(roots),
    sum(roots[i] * roots[j] for i, j in [(0, 1), (0, 2), (1, 2)]),
    -prod(roots),
)
Y = isqrt(C)
assert Y * Y == C
b8 = 4 * A * C - B * B
p = 103
a, d, b, c = Q(-55, 36), Q(-27, 20), Q(5, 9), Q(0)
e, f = (b - a) / (b - d), (c - a) / (c - d)


def mod(x, m):
    return x.numerator * pow(x.denominator, -1, m) % m


@lru_cache(None)
def psi(n, m):
    def f(k):
        return psi(k, m)

    if n < 0:
        return (-f(-n)) % m
    if n < 5:
        return (0, 1, 2 * Y, b8, 2 * Y * (2 * B * b8 - 16 * C * C))[n] % m
    h = n // 2
    if n % 2:
        return (f(h + 2) * f(h) ** 3 - f(h - 1) * f(h + 1) ** 3) % m
    return (
        f(h)
        * (f(h + 2) * f(h - 1) ** 2 - f(h - 2) * f(h + 1) ** 2)
        * pow(2 * Y, -1, m)
        % m
    )


def multiple(h, m):
    def f(k):
        return psi(k, m)

    x = -f(h + 1) * f(h - 1) * pow(f(h), -2, m) % m
    y = (
        (f(h + 2) * f(h - 1) ** 2 - f(h - 2) * f(h + 1) ** 2)
        * pow(4 * Y * f(h) ** 3, -1, m)
        % m
    )
    assert (y * y - prod(x - root for root in roots)) % m == 0
    return x, y


def models(x, m, rs):
    u = x * pow(1485, -1, m) % m
    G, H = u - a, u - d
    bb = mod((e * H - G) * (f * H - G), m)
    return [(mod(-2 * (i * rs * H - G), m), bb) for i in (-1, 1)]


def ratio(h):
    m = p * p
    assert 514**2 % m == mod(e * f, m)
    x, y = multiple(h, m)
    assert x * pow(1485, -1, m) % m == 4326 * ((h - 1) // 4) % m
    curves = models(x, m, 514)

    def numerator(a, B):
        assert (a * a - 4 * B) % m
        return (a * a - 3 * B) ** 3 * pow(a * a - 4 * B, -1, m) % m

    (a1, B1), (a2, B2) = curves
    assert B1 == B2 and B1 % p == 0
    return numerator(a1, B1) * pow(numerator(a2, B2), -1, m) % m


def ordinary(p, order, indices, k):
    assert all(p % d for d in range(2, isqrt(p) + 1))
    assert next(i for i in range(1, order + 1) if not psi(i, p)) == order
    rs = next(z for z in range(p) if z * z % p == mod(e * f, p))
    squares = {i * i % p for i in range(1, p)}

    def trace(a, b):
        assert (b * (a * a - 4 * b)) % p != 0
        values = [i * (i * i + a * i + b) % p for i in range(p)]
        count = 1 + sum(1 if v == 0 else 2 if v in squares else 0 for v in values)
        return p + 1 - count

    for h in indices:
        x, y = multiple(h, p)
        if k:
            x = ((y - 15876) ** 2 * pow(x - 1296, -2, p) - A - x - 1296) % p
        traces = [trace(*curve) for curve in models(x, p, rs)]
        det = prod(t * t - 4 * p for t in traces)
        assert all(t % p for t in traces) and isqrt(det) ** 2 != det
        print(
            "p,h,k,u,traces,disc",
            p,
            h,
            k,
            x * pow(1485, -1, p) % p,
            traces,
            [t * t - 4 * p for t in traces],
        )


if __name__ == "__main__":
    assert next(n for n in range(1, 5) if not psi(n, p)) == 4
    survivors = []
    for n in range(p):
        h = 1 + 4 * n
        value = pow(ratio(h), 102, p * p)
        assert value == (1 + p * (57 + 41 * n)) % (p * p)
        if value == 1:
            survivors.append(h)
    assert survivors == [317]
    print("103-adic candidates after sign modulo 412", survivors)
    ordinary(61, 8, [1, 3, 5, 7], 1)
    ordinary(8573, 206, [317], 0)
