"""Finite constants and a short uniform sieve. Uses the anchor group result of [1]."""

import math
import sys
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "quadratic3457"))
from data import dE, prime, sqrtq
from data import red as red
from sieve import P, S, add, mul, point

if not __debug__:
    raise RuntimeError("Enable assertion checks.")

anchors = (F(-55, 36), F(-27, 20), F(5, 9))


def outer(h):
    x = mul(h, P)
    return [F(add(x, mul(j, S))[0], 1485) for j in range(3)]


def entries(h, j):
    u = outer(h)
    v = u.pop(j)
    return list(anchors) + u, v


def constants():
    assert mul(3, S) is None and S[1] != 0
    assert outer(1) == [0, F(-32, 45), F(13, 20)]
    bad = (2, 3, 5, 7, 11, 13, 17, 19, 23)

    def smooth(n):
        n = abs(n)
        assert n
        for b in bad:
            while not n % b:
                n //= b
        assert n == 1

    smooth(dE * 1485)
    for x, y in combinations([*anchors, *outer(1)], 2):
        smooth((x - y).numerator)
        smooth((x - y).denominator)
    D = math.isqrt(mul(12, P)[0].denominator)
    assert D == 394668810340643749612484314048457384832071045882520
    assert D * D == mul(12, P)[0].denominator and D % math.prod(bad) == 0
    s, b = S
    fp = 3 * s**2 + 1202 * s - 4469256
    assert fp == 2127384
    # Bound |Y| by 3 |t|^(3/2), and then majorize at |t| = D.
    assert D > max(abs(s - r) for r in (-2673, 972, 1100))
    assert F(fp, D) + F(2 * b**2, D**2) + F(6 * b, math.isqrt(D)) < 1
    for a, d in zip(anchors, [29 * 149, 1129, 106]):
        assert d > 1 and math.isqrt(d) ** 2 != d
        assert sqrtq((1 + a * a) / d) > 0
        assert all(1 + a * t > 0 for t in anchors)
        assert 1485 * a != s
    # Cross ratio of (infinity,e1,e2,e3) up to inversion is real,
    # and is neither harmonic nor equianharmonic.
    z = F(1100 + 2673, 972 + 2673)
    assert z not in (-1, 2, F(1, 2)) and z * z - z + 1
    for p, r in ((103, 4), (41, 12)):
        a, b = point(P, p), point(S, p)
        assert mul(r, a, p) is None and all(mul(n, a, p) for n in range(1, r))
        assert p == 103 or mul(8, a, p) == b
        for h in range(1, r, 2):
            orb = [add(mul(h, a, p), mul(j, b, p), p) for j in range(3)]
            zeros = [i for i, t in enumerate(orb) if t and t[0] == 0]
            assert zeros == [0 if p == 103 or h in (1, 11) else 1 if h in (3, 5) else 2]
            if p == 103:
                assert {
                    (-(1485**2) * pow(Q[0], -1, p)) % p if Q[0] else None for Q in orb
                } == {None, 21, 83}
    assert {e % 103 for e in (-2673, 972, 1100)} == {5, 45, 70}
    print(
        "Group, cross ratio, exceptional primes, square classes and real bound verified."
    )
    print("D =", D)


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


if __name__ == "__main__":
    constants()
    disk()
