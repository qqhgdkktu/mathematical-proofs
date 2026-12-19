"""Dyadic square-class certificates for the two B_01 curves.

This program checks the finite part of the proof for all U = 1 mod 8.
A disk is accepted only with independent local abscissa witnesses having
stable square classes on the entire disk, or with a designated pole handled
by the analytic lemma in the paper. No finite search failure is conclusive.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from parity_check import outer, parameter, red, root, val

if not __debug__:
    raise RuntimeError("Enable assertion checks.")

N = 112
M = 2**N
e, f = red(F(375, 343), M), red(F(275, 243), M)
r, s = root(F(375, 343), N), root(F(275, 243), N)
a, d = red(F(-55, 9), M), red(F(-27, 5), M)
delta = (a - d) % M
assert delta % 64 == 32 and a % 32 == d % 32 == 1


def v(x):
    """Truncated valuation for an integer known modulo 2^N."""
    y = x % M
    return (y & -y).bit_length() - 1 if y else N


def cls(x):
    n = v(x)
    assert n + 3 <= N
    return (n % 2) + 2 * (((x >> n) % 8) // 2)


def models(i, j):
    """Return coefficient lists for A0+A1 U and B0+B1 U+B2 U^2."""
    R, T = i * r, j * s
    L = (1 - R) * (1 - T) * delta % M
    A0, A1 = -2 * L * (a - d * R * T), -2 * L * (R * T - 1)
    B0 = L * L * (a - d * e) * (a - d * f)
    B1 = L * L * ((e - 1) * (a - d * f) + (f - 1) * (a - d * e))
    B2 = L * L * (e - 1) * (f - 1)
    F2 = 4 * L * L * (R - T) ** 2
    F0, F1 = F2 * a * d, -F2 * (a + d)
    assert (A0 * A0 - 4 * B0 - F0) % M == 0
    assert (2 * A0 * A1 - 4 * B1 - F1) % M == 0
    assert (A1 * A1 - 4 * B2 - F2) % M == 0
    left = (A0, A1, B0, B1, B2)
    right = (-2 * A0, -2 * A1, F0, F1, F2)
    return [tuple(x % M for x in q) for q in (left, right)]


def coefficients(row, u):
    """Translate a coefficient list from U to u+t."""
    A0, A1, B0, B1, B2 = row
    return (
        (A0 + A1 * u) % M,
        A1,
        (B0 + B1 * u + B2 * u * u) % M,
        (B1 + 2 * B2 * u) % M,
        B2,
    )


def witness(row, n, x):
    """Return a certified image class or the zero vector."""
    A, dA, B, dB, b2 = row
    z = (x * x + A * x + B) % M
    w = v(z)
    if w + 3 > N or min(n + v(dA * x + dB), 2 * n + v(b2)) < w + 3:
        return 0
    if not x:
        return cls(B)
    return cls(x) if cls(x) == cls(z) else 0


def abscissae():
    yield 0
    for m in range(1, 256, 2):
        for power in (15, 16, 17, 14):
            yield m << power


def dimensions(pair, u, n):
    rows = [coefficients(q, u) for q in pair]
    span = [{0}, {0}]
    for x in abscissae():
        for k, row in enumerate(rows):
            value = witness(row, n, x)
            if value not in span[k]:
                span[k] |= {y ^ value for y in span[k]}
                if len(span[0]) * len(span[1]) == 8:
                    return len(span[0]).bit_length() - 1
    return None


mixed = [models(1, -1), models(-1, 1)]


def scan(u=1, n=3):
    """Inductively partition 1+8 Z_2, starting with this single disk."""
    if n == 10 and u in (a % 1024, d % 1024):
        return [(u, n, None)]
    if n >= 5 and n > max(v(u - a), v(u - d)):
        dims = [dimensions(pair, u, n) for pair in mixed]
        if None not in dims:
            same = int((v(u - a) + v(u - d)) % 2 == 0)
            parity = (sum(dims) + same) % 2
            assert parity == int(u % 32 != 17)
            return [(u, n, parity)]
    assert n < 16, (u, n)
    return scan(u, n + 1) + scan(u + 2**n, n + 1)


def centers():
    for u, want in [(a, [5, 14, 6, 1]), (d, [5, 2, 10, 1])]:
        keys = []
        for i, j in product((1, -1), repeat=2):
            A1 = coefficients(models(i, j)[1], u)[0]
            keys.append(cls(A1))
            R, T = i * r, j * s
            assert v(R - T) == (6 if i == j else 1)
            assert v(R * T - 1) == (5 if i == j else 1)
        assert keys == list(map(cls, want))
        assert keys[0] ^ keys[1] ^ keys[2] ^ keys[3] == 0
        print("center", u % 1024, "dual quadratic classes", want)


def period():
    assert parameter(48, 2) == 5
    odd = [[], []]
    for h in range(1, 48, 2):
        for k, u in enumerate(outer(h)[1:]):
            if val(u) == -2:
                t = red(4 * u, 32)
                assert t in (1, 9, 17, 25)
                if t != 17:
                    odd[k].append(h)
            else:
                assert val(u) >= 5
    assert odd == [[17, 23, 29, 35, 41, 47], [1, 7, 13, 19, 25, 31]]
    assert sorted((-h) % 48 for h in odd[0]) == odd[1]
    print("Odd classes modulo 48 for k=1,2:", odd)
    print("With h=1 mod 4:", [[h for h in row if h % 4 == 1] for row in odd])


if __name__ == "__main__":
    centers()
    data = scan()
    assert sum(2 ** (16 - n) for u, n, t in data) == 2**13
    deep = [u for u, n, t in data if t is None]
    assert sorted(deep) == sorted((a % 1024, d % 1024))
    depths = Counter(n for u, n, t in data if t is not None)
    print("Certified ordinary disks by depth:", dict(sorted(depths.items())))
    print("Ordinary disks:", sum(depths.values()), "analytic disks:", len(deep))
    period()
