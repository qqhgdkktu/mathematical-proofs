"""Small regressions. Real rational input, zero dot product, local/global gap, corrupted data."""

from fractions import Fraction as F
from math import isqrt
import covers as c
import audit as a
from support import sf
from triangles import triangle
from itertools import permutations


def square(x):
    return x >= 0 and all(isqrt(z) ** 2 == z for z in [x.numerator, x.denominator])


def label(x):
    N = 1 + x * x
    assert x and square(N)
    k = F(isqrt(N.numerator), isqrt(N.denominator))
    h = 2 * (1 + 1 / k)
    return sf(k.numerator * k.denominator), sf(h.numerator * h.denominator)


def second(T, primes):
    V = a.edges(T)
    L = {a.full(V)}
    for p in primes:
        L = {r for old in L for r in a.assignments(V, p, old)}
    return bool(L)


def run():
    for d, k in [
        (1, (1, 119, 1330)),
        (1, (1, 226439, 245266834)),
        (1, (1, 3641519, 534501730)),
        (2329, (1, 959, 3097570)),
    ]:
        for row in permutations(k):
            assert triangle(d, row)
    for k in [(1, 15, 39), (1, 65, 39)]:
        assert triangle(1, k) is None
    try:
        triangle(1, (1, 119, 4))
    except ValueError:
        pass
    else:
        raise AssertionError("squareful parameter accepted")
    print(
        "four triangle obstructions, all permutations, two controls, invalid input OK"
    )
    assert c.TESTS == a.Q
    for x in [F(4, 3), F(12, 5)]:
        y = F(-5, 12)
        assert square(1 + x * y)
        T = label(x), label(y)
        for f in [c.stage, second]:
            assert f(T, c.TESTS)
        print("rational pair", x, y, "dot", 1 + x * y, T, "accepted")
    T = ((119, 1), (1330, 2))
    for f in [c.stage, second]:
        assert all(f(T, [p]) for p in c.TESTS)
        assert not f(T, [3, 19])
        assert not f(T, [19, 3])
    print("119,1330 pass separately at 3,7,11,19,23 and fail jointly at 3,19")
    e = (119, 1)
    old = c.data[e]
    try:
        c.conics.cache_clear()
        c.data[e] = ((1, 1, 1), old[1])
        try:
            c.conics(*e)
        except AssertionError:
            print("invalid tangent rejected")
        else:
            raise AssertionError("corrupt data accepted")
    finally:
        c.data[e] = old
        c.conics.cache_clear()
    c.conics(*e)


if __name__ == "__main__":
    run()
