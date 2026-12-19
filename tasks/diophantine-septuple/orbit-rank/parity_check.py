"""Finite equalities and residue checks used in the parity argument.

Run with Python 3 and the sibling quartic13/orbit.py on the import path.
Only the standard library is needed. The local image arguments are in the text.
"""

from fractions import Fraction as F
from itertools import permutations, product
from pathlib import Path
import math
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "quartic13"))
from orbit import P, S, anchors, add, mul, outer, red

if not __debug__:
    raise RuntimeError("Enable assertion checks.")


def val(x, p=2):
    if not x:
        return math.inf
    z = F(x)
    w = 0
    while not z.numerator % p:
        z /= p
        w += 1
    while not z.denominator % p:
        z *= p
        w -= 1
    return w


def square(x):
    return (
        x > 0
        and math.isqrt(x.numerator) ** 2 == x.numerator
        and math.isqrt(x.denominator) ** 2 == x.denominator
    )


def cls(x, p):
    w = val(x, p)
    unit = F(x) / F(p) ** w
    if p == 2:
        return (w % 2, red(unit, 8))
    return (w % 2, pow(red(unit, p), (p - 1) // 2, p))


def parameter(t, p):
    x, y = mul(t, P)
    return val(x, p) - val(y, p)


def points():
    for p, t, j in [(2, 6, 2), (5, 2, 1), (7, 6, 2), (11, 4, 1), (2, 48, 5)]:
        assert parameter(t, p) == j
        assert val(mul(t, P)[0], p) == -2 * j
    for p, hs in [(2, [1, 3, -1]), (5, [1]), (7, [1, 3, -1]), (11, [1, -1])]:
        for h, k in product(hs, (1, 2)):
            x, y = add(mul(h, P), mul(k, S))
            u = x / 1485
            if p == 2 and (h, k) in [(1, 2), (-1, 1)]:
                assert val(u) == -2 and val(y) == -3
                continue
            assert min(val(x, p), val(y, p)) >= 0
            if p == 2:
                assert val(x) >= 5 and val(y) == 2
                assert val(3 * x**2 + 1202 * x - 4469256) > 0
            if p == 5:
                assert red(5 * u, p) == 2
            if p == 7:
                assert red(u, p) == 1
            if p == 11:
                assert red(u, p) in (1, p - 1) and val(y, p) >= 1
    assert parameter(12, 2) >= 3
    assert [red(outer(h)[k], 64) for h, k in ((1, 1), (5, 2), (9, 1))] == [32, 0, 0]
    print("Formal increments and representatives modulo 12 verified.")


def anchors_check():
    ts = (*anchors, F(0))
    a = ts[0]
    pcs = [2, 3, 5, 7, 11]
    for j, (e0, f0, r0, s0, t0, counts) in enumerate(
        [
            ("375/343", "275/243", 105, 33, 21, [4, 2, 1, 1, 1]),
            ("-32/343", "-11/4", -14, -11, 7, [1, 4, 4, 1, 1]),
            ("-32/243", "15/4", -6, 15, -3, [1, 1, 2, 4, 4]),
        ],
        start=1,
    ):
        d = ts[j]
        e, f = [(t - a) / (t - d) for t in ts if t not in (a, d)]
        assert e == F(e0) and f == F(f0)
        assert square(e / r0) and square(f / s0) and square((1 - e) * (1 - f) / t0)
        for t in (a - d, e, f, e - f, 1 - e, 1 - f):
            z = abs(t.numerator * t.denominator)
            for p in pcs:
                while z % p == 0:
                    z //= p
            assert z == 1
        for p, number in zip(pcs, counts):
            assert len({cls(x, p) for x in (1, e, f, e * f)}) * number == 4
        if j == 1:
            assert cls(e * f, 3) == (0, 1)
            assert red(5 * d, 5) == 2 and val(e, 5) > 0 and val(f, 5) > 0
        if j <= 2:
            assert (red(a, 7), red(d, 7), red(f, 7)) == (1, 6, 6)
            assert val(e, 7) == -3
            assert pow(2, 3, 7) == 1
            for u in (-1, 1):
                g = (u - a) / (u - d)
                assert all(val(x, 11) == 0 for x in (g, 1 - g, e - g, f - g, e - f))
        if j == 2:
            assert cls(t0, 3) == (0, 1)
            assert [val(x, 5) for x in (1 - e, 1 - f, e - f, a - d)] == [3, 1, 1, 2]
            assert cls(1 - f, 2) == (0, 7)
        if j == 3:
            assert cls(t0, 7) == (0, 1) and cls(t0, 11) == (0, 10)
            assert [val(x, 5) for x in (1 - e, f, a)] == [2, 1, 1]
            assert red((1 - e) / 25, 5) == 2 and red(5 * ts[1], 5) == 2
            assert [val(x, 11) for x in (1 - e, 1 - f, e - f, a)] == [1, 1, 1, 1]
            for u in (-1, 1):
                g = (u - a) / (u - d)
                assert all(val(x, 11) == 1 for x in (1 - g, e - g, f - g))
        print("Pair", j, "place counts at 2,3,5,7,11:", counts)


def root(x, n):
    t = red(x, 1 << (n + 1))
    assert t % 8 == 1
    y = 1
    for m in range(3, n + 1):
        if ((t - y * y) >> m) & 1:
            y += 1 << (m - 1)
    assert (y * y - t) % (1 << (n + 1)) == 0 and y % 4 == 1
    return y


def table():
    e, f = F(375, 343), F(275, 243)
    v = 48
    r, s = root(e, v), root(f, v)
    rows = []
    for R, T in product([r, -r], [s, -s]):
        A = -2 * (1 - R) * (1 - T) * (1 - f) * (R * T - f)
        n = val(A)
        assert n + 3 < v
        rows.append((val(R - T), n, red(A / 2**n, 8)))
    assert rows == [(6, 20, 5), (1, 12, 5), (1, 12, 1), (6, 14, 1)]
    print("Dyadic table for 01:", rows)


def deep_unit():
    # y^4+8y^2+1=0, s=-(y^2+4)/2, pi=1+y.
    def mul4(u, v):
        a = [0] * 7
        for i, j in product(range(4), repeat=2):
            a[i + j] += u[i] * v[j]
        for j in (6, 5, 4):
            a[j - 2] -= 8 * a[j]
            a[j - 4] -= a[j]
        return a[:4]

    y = [0, 1, 0, 0]
    s = [-2, 0, F(-1, 2), 0]
    assert mul4(s, s) == [F(15, 4), 0, 0, 0]
    p2 = [1, 2, 1, 0]
    q = [2, 2, 1, 0]
    z = mul4([3, 0, F(1, 2), 0], mul4(p2, p2))
    t = [a - b for a, b in zip(z, mul4(q, q))]
    assert t == [-2, 2, 2, -6]
    mat = [t]
    for _ in range(3):
        mat.append(mul4(y, mat[-1]))
    norm = 0
    for perm in permutations(range(4)):
        inv = sum(perm[i] > perm[j] for i in range(4) for j in range(i + 1, 4))
        norm += (-1) ** inv * math.prod(mat[i][perm[i]] for i in range(4))
    assert norm == 117376 and val(norm) == 7
    print("Dyadic norm for 03:", norm, "valuation", val(norm))


if __name__ == "__main__":
    points()
    anchors_check()
    table()
    deep_unit()
