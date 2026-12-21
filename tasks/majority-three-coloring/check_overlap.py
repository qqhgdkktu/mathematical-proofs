"""Exact rational bounds for degree 73, with either of two intersection caps.

Run with Python 3.9+ (standard library only). Decimal output is rounded up
by integer division. No decision uses a floating-point approximation.
"""

from fractions import Fraction as Q
from functools import lru_cache
from math import comb, factorial

K, H, Z = 73, 6, Q(1003, 1000)
LIGHT, REGULAR = Q(28, 100), Q(52, 100)
TILTS = (0, 0, 200, 194, 190, 186, 182, 176, 172, 168, 164, 160)
FULL = (73, 37)


def guard(r):
    return 72 - r, 36 - r


@lru_cache(None)
def tail(m, t):
    assert m >= 0
    return Q(sum(comb(m, i) * 2 ** (m - i) for i in range(max(t, 0), m + 1)), 3**m)


def site_checks():
    for m, t in [FULL] + [guard(i) for i in range(H)]:
        for n in range(t - 1, m):
            mass = tail(n, t - 1) - tail(n, t)
            assert mass <= 3 * LIGHT * tail(m, t) * (1 - tail(n, t))


@lru_cache(None)
def cycles(s, w):
    if s == 0:
        return Q(1)
    return w * sum(
        comb(s - 1, j - 1) * factorial(j - 1) * cycles(s - j, w)
        for j in range(2, s + 1)
    )


@lru_cache(None)
def forest(g, k, q):
    """Sum q^(k - number of cycles) over the (g - 1)^k parent selections."""
    return q**k * sum(
        comb(k, s) * cycles(s, 1 / q - 1) * (g - 1) ** (k - s)
        for s in range(k + 1)
    )


@lru_cache(None)
def group(cap, closed, anchors, g, r=None):
    """Bound for one label, possibly including a guard with r earlier gains."""
    if g == 0:
        assert r is None
        return Q(1)
    if g == 1:
        return tail(*(FULL if r is None else guard(r))) / 3

    a = Q(TILTS[g], 100)
    mean = (2 + a) / 3
    ratio = (2 + a**2) / (3 * mean**2)
    assert 1 <= a and a / (2 + a) <= REGULAR and ratio >= 1
    for j in range(1, g + 1):
        assert (2 + a**j) / (3 * mean**j) <= ratio ** comb(j, 2)
    n = (cap + 1 - closed) * (g - 1) + 1

    def envelope(m, t):
        assert n <= m
        return mean**n * max(tail(m - n, t - j) / a**j for j in range(n + 1))

    factors = [(a / mean) ** d / ratio ** comb(d + closed, 2) for d in range(g)]
    bound = max(factors)
    mu = max((factors[d] - 1) / d for d in range(1, g))
    assert factors[0] == 1 and mu >= 0
    b = min(g, anchors)
    free = g - b
    q = Q(cap, 67)
    average = sum(
        comb(free, k) * mu**k * forest(g, k, q) for k in range(free + 1)
    )
    result = bound**b * min(bound**free, average) * ratio ** (cap * comb(g, 2)) / 3**g
    if r is None:
        return result * envelope(*FULL) ** g
    return result * envelope(*FULL) ** (g - 1) * envelope(*guard(r))


def cost(g, m=73):
    return 1 + (LIGHT if g == 1 else REGULAR) * m


def danger():
    prob = Q(2, 3**K) * sum(
        comb(K, i) * comb(K - i, j)
        for i in range(37, K + 1)
        for j in range(37 - H, K - i + 1)
    )
    return 74 * Z**74 * prob / (Z - 1)


def crowd(cap, closed):
    k = H + 1
    value = Q(0)
    for i in range(k + 1):
        for j in range(k - i + 1):
            sizes = (i, j, k - i - j)
            term = comb(k, i) * comb(k - i, j) * sum(g * cost(g) for g in sizes)
            for g in sizes:
                term *= group(cap, closed, 1, g)
            value += term
    return comb(K, k) * Z ** (74 * k) * value / (Z - 1)


def obstruction(cap, closed, r, t):
    count = K * (K - 1) * comb(K - 1, r) * comb(K - 1, t)
    value = Q(0)
    for i in range(r + 1):
        for j in range(t + 1):
            a, b, c = 1 + i + j, 1 + t - j, 1 + r - i
            charge = (
                a * cost(a)
                + cost(b, 72 - r) + (b - 1) * cost(b)
                + cost(c, 72 - t) + (c - 1) * cost(c)
            )
            value += (
                comb(r, i) * comb(t, j) * charge
                * group(cap, closed, 2, a)
                * group(cap, closed, 2, b, r)
                * group(cap, closed, 2, c, t)
            )
    support = 220 + 73 * (r + t)
    return Q(3 * count, 1 + r + t) * Z**support * value / (Z - 1)


def loads(cap, closed):
    d = danger()
    u = crowd(cap, closed)
    t0 = obstruction(cap, closed, 0, 0)
    rest = sum(
        obstruction(cap, closed, r, t)
        for r in range(H)
        for t in range(H)
        if r + t
    )
    return d, u, t0, rest, d + u + t0 + rest


def ceiling(x, digits=9):
    n = -(-x.numerator * 10**digits // x.denominator)
    return f"{n // 10**digits}.{n % 10**digits:0{digits}d}"


def check():
    site_checks()
    # Conditional mean and weighted preimage bound in the counting argument.
    assert 492 * tail(73, 37) * Z**74 < 1
    assert (Q(3, 1) / (Z * Q(1002, 1000) * Q(29434, 10000)))**492 > 1000
    for cap, closed, goal in [(5, 1, 905), (4, 0, 932)]:
        print("Closed" if closed else "Open", "cap", cap)
        values = loads(cap, closed)
        for name, value in zip(("D", "U", "T00", "T later", "total"), values):
            assert value > 0
            print(f"{name:>9} <= {ceiling(value)}")
        assert values[-1] < Q(goal, 1000)
        # With D and T00 alone the bound is independent of all intersections.
        assert values[0] + values[2] < Q(251, 1000)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check()
