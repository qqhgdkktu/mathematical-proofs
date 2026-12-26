"""Supply a local degree-two divisor over the unramified quadratic extension of Q2."""

from fractions import Fraction as Q
import itertools, math


# Integral ring Z_2[z]/(z^2+z+1). A unit is square iff it is square mod 8.
def mul(x, y):
    a, b = x
    c, d = y
    return a * c - b * d, a * d + b * c - b * d


def norm(x):
    a, b = x
    return a * a - a * b + b * b


def unit(t):
    a, b = t
    return a % 8, b % 8


squares = {
    unit(mul((a, b), (a, b)))
    for a, b in itertools.product(range(8), repeat=2)
    if (a | b) & 1
}


def image(R, a, b):
    assert b != 0
    f = (1, 0)
    vals = []
    for x in R:
        z = (a - x, b)
        f = mul(f, z)
        vals.append(norm(z))
    while all(x % 4 == 0 for x in f):
        f = (f[0] // 4, f[1] // 4)
    if unit(f) in squares:
        return vals
