"""Check all 581 determinants using division polynomials at P modulo 83^2."""

from fractions import Fraction
from functools import lru_cache
from math import prod

from arithmetic import P, S, anchors, entries, red
from cantor import logarithms
from local83 import EXPECTED

p = 83
m = p**2
a2, a4, a6 = 601, -4469256, 2857971600
b4, b6, b8 = 2 * a4, 4 * a6, 4 * a2 * a6 - a4 * a4
y0 = P[1]
assert P[0] == 0 and y0**2 == a6


@lru_cache(None)
def psi(n):
    # Standard Weierstrass division polynomials evaluated at X(P)=0.
    if n < 0:
        return -psi(-n) % m
    if n < 5:
        return (0, 1, 2 * y0, b8, 2 * y0 * (b4 * b8 - b6 * b6))[n] % m
    k = n // 2
    if n % 2:
        return (psi(k + 2) * psi(k) ** 3 - psi(k - 1) * psi(k + 1) ** 3) % m
    return (
        psi(k)
        * pow(2 * y0, -1, m)
        * (psi(k + 2) * psi(k - 1) ** 2 - psi(k - 2) * psi(k + 1) ** 2)
    ) % m


@lru_cache(None)
def three(h):
    x = -psi(h - 1) * psi(h + 1) * pow(psi(h), -2, m) % m
    y = (
        (psi(h + 2) * psi(h - 1) ** 2 - psi(h - 2) * psi(h + 1) ** 2)
        * pow(4 * y0 * psi(h) ** 3, -1, m)
        % m
    )
    assert (y * y - (x + 2673) * (x - 972) * (x - 1100)) % m == 0
    s, t = S

    def shift(sign):
        slope = (y - sign * t) * pow(x - s, -1, m) % m
        return (slope * slope - a2 - x - s) % m

    return tuple(Fraction(z * pow(1485, -1, m) % m) for z in (x, shift(1), shift(-1)))


def inputs(h, j):
    t = list(three(h))
    u = t.pop(j)
    return list(anchors) + t, u


def run():
    count = 0
    for (r, j0), (n, _, _, d0, d1, d2, zeros) in EXPECTED.items():
        failures = []
        columns = []
        ordinates = set()
        for k in range(p):
            h, j = r + 14 * k, (j0 + k) % 3
            points, other = inputs(h, j)
            if k in (0, 1, 2):
                t, u = entries(h, j)
                assert [red(x, m) for x in t + [u]] == [
                    red(x, m) for x in points + [other]
                ]
            f = red(prod(1 + other * x for x in points), p)
            ordinates.add(next(i for i in range(1, p) if i * i % p == f))
            size, (a, c), (b, d) = logarithms(h, j, p, input_points=inputs)
            assert size == n
            det = (a * d - b * c) % p
            assert det == (d0 + d1 * k + d2 * k * k) % p
            if not det:
                failures.append(k)
            columns.append((a, c, b, d))
            count += 1
        assert failures == zeros and len(ordinates) == 1
        for line in zip(*columns):
            assert all(
                (u - line[0] - k * (line[1] - line[0])) % p == 0
                for k, u in enumerate(line)
            )
        print("r j0", r, j0, "ordinate", min(ordinates), "zeros", failures)
    assert count == 581
    print(count, "determinants and both logarithm columns checked.")


if __name__ == "__main__":
    run()
