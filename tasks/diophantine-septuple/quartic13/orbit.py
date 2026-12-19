"""Rational group law and orbit sieve, adapted from the two previous notes."""

import math
from fractions import Fraction as F
from itertools import combinations

if not __debug__:
    raise RuntimeError("Enable assertion checks.")

anchors = F(-55, 36), F(-27, 20), F(5, 9)
dE = 16 * math.prod((a - b) ** 2 for a, b in combinations((-2673, 972, 1100), 2))


def red(x, m):
    return int(x.numerator * pow(x.denominator, -1, m) % m)


def prime(p):
    return p >= 2 and all(p % d for d in range(2, math.isqrt(p) + 1))


P = (0, 53460)
S = (1296, 15876)
A, B, C = 601, -4469256, 2857971600
assert all(y * y == x**3 + A * x * x + B * x + C for x, y in (P, S))


def add(L, R, p=None):
    if L is None:
        return R
    if R is None:
        return L
    x, y = L
    w, z = R
    if x == w:
        if ((y + z) % p if p else y + z) == 0:
            return None
        assert y == z
        u, v = 3 * x * x + 2 * A * x + B, 2 * y
    else:
        u, v = z - y, w - x
    slope = u * pow(v, -1, p) % p if p else F(u, v)
    t = slope * slope - A - x - w
    r = slope * (x - t) - y
    return (t % p, r % p) if p else (t, r)


def mul(n, X, p=None):
    if n < 0:
        if X is None:
            return None
        x, y = X
        return mul(-n, (x, -y if p is None else (-y) % p), p)
    R = None
    for bit in bin(n)[2:]:
        R = add(R, R, p)
        if bit == "1":
            R = add(R, X, p)
    return R


def point(Z, p):
    return tuple(red(t, p) for t in Z)


def outer(h):
    x = mul(h, P)
    return [F(add(x, mul(j, S))[0], 1485) for j in range(3)]


def projective(q, r):
    assert prime(q) and dE % q and 1485 % q and q > 2
    a, b = point(P, q), point(S, q)
    assert mul(r, a, q) is None and mul(3, b, q) is None

    def coord(Pt):
        return Pt[0] if Pt is not None else None

    def orbit(h):
        return [coord(add(mul(h, a, q), mul(j, b, q), q)) for j in range(3)]

    def test(x, y):
        if x is None and y is None:
            return True
        t = y if x is None else x if y is None else 1485**2 + x * y
        return pow(t, (q - 1) // 2, q) != q - 1

    return [orbit(i) for i in range(r)], test


# A subset of the sieve in ../unbounded/elliptic/uniform.json.
STEPS = [
    (3, [(199, 3), (13, 6), (23, 12)]),
    (5, [(101, 10), (137, 10), (3547, 15), (74353, 15)]),
    (7, [(67, 7), (2203, 14), (3607, 14), (433, 21), (499, 21), (503, 28)]),
    (
        83,
        [(5839, 166), (65033, 166), (3931, 249), (9931, 415), (947, 498), (1931, 498)],
    ),
]


def disk():
    for h in (1, 3, 7, 13):
        u = outer(h)
        assert outer(-h) == [u[0], u[2], u[1]]
        assert add(mul(h, P), mul(-h, P)) is None
        for p in (83, 103):
            q = point(P, p)
            assert add(mul(-h, q, p), mul(h, q, p), p) is None
    assert mul(-1, None) is None and mul(0, P) is None
    orbit, test = projective(103, 4)
    assert {
        j
        for m in (1, 3)
        for h in (1, 3)
        for j in range(3)
        if all(test(t, orbit[m][j]) for t in orbit[h])
    } == {0}
    M = 4
    for step, tests in STEPS:
        period = math.lcm(2, *(r for q, r in tests))
        keep = {u: set(range(1, period, 2)) for u in range(1, step)}
        for q, r in tests:
            assert M * step % r == 0
            orbit, test = projective(q, r)
            for u in list(keep):
                x = orbit[(1 + M * u) % r][0]
                good = {h for h in range(r) if all(test(x, t) for t in orbit[h])}
                keep[u] = {h for h in keep[u] if h % r in good}
                if not keep[u]:
                    del keep[u]
        assert not keep, (step, list(keep))
        M *= step
        print("after", step, "index 1 modulo", M)
    assert M == 34860 and M % (42 * 83) == 0
    assert mul(42, point(P, 83), 83) is None

    for p, r in ((83, 42), (103, 4), (1091, 24)):
        assert next(k for k in range(1, r + 1) if mul(k, point(P, p), p) is None) == r
        print("ord(P)", p, r)
    q = 1091
    orbit, test = projective(q, 24)
    assert (2 * M) % 24 == 0 and mul(1 + M, point(P, q), q) == (361, 216)
    failures = [
        [j for j, t in enumerate(orbit[h]) if not test(361, t)] for h in range(1, 24, 2)
    ]
    assert failures == [[1]] * 4 + [[0]] * 4 + [[2]] * 4
    M *= 2
    assert M == 69720 and M % (4 * 42) == 0 and M % (2 * 4) == 0
    print("after 1091 index 1 modulo", M)


if __name__ == "__main__":
    disk()
