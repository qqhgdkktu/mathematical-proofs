"""The unique rational sign giving a square in the biquadratic field."""

from fractions import Fraction as F
from itertools import combinations
import math
from orbit import anchors

t = [*anchors, F(0)]


def coords(a, b, c, d):
    return (b - a) / (b - d), (c - a) / (c - d)


def sq(x):
    if x < 0:
        return None
    a, b = math.isqrt(x.numerator), math.isqrt(x.denominator)
    return F(a, b) if x == F(a * a, b * b) else None


def marker(x, a, d, e, f):
    w = sq((1 + a * x) / (1 + d * x))
    assert w
    for v in (w, -w):
        y, z = sq((v * v - e) / (1 - e)), sq((v * v - f) / (1 - f))
        for sign1, sign2 in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
            c1, c2 = (v - e) / (1 - e) + sign1 * y, (v - f) / (1 - f) + sign2 * z
            b1, b2 = (v - 1) / (1 - e), (v - 1) / (1 - f)
            S = sq(c1 * c2)
            if S:
                return v, (
                    c1 * c2 / (2 * S),
                    b1 * c2 / (2 * S),
                    c1 * b2 / (2 * S),
                    b1 * b2 / (2 * S),
                )
    raise AssertionError


def model(i, j):
    a, d = t[i], t[j]
    b, c = [t[k] for k in range(4) if k not in [i, j]]
    e, f = coords(a, b, c, d)
    return a, d, e, f


def check():
    for i, j in combinations(range(4), 2):
        a, d, e, f = model(i, j)
        assert all(sq(x) is None for x in (e, f, e * f))
        assert all(sq((1 - e) * (1 - f) / v) is None for v in (1, e, f, e * f))
        print("pair", i, j, "e,f", e, f, "norm class outside <e,f>")


if __name__ == "__main__":
    check()
