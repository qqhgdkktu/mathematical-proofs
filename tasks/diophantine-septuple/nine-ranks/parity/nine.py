"""Parity of all nine first 2-Selmer bounds and the finite local certificates.

This uses Python 3 and the standard library only. The proof of the
two excluded disks, and the other analytic cases, is in nine.tex. Vector
entries are ordered by k=0,1,2, then by the three pairs 01,02,03.
"""

from collections import Counter
from itertools import product
import json
from pathlib import Path

# Rational arithmetic used only to establish short local periods.
from fractions import Fraction as F
import math

P, S = (F(0), F(53460)), (F(1296), F(15876))
anchors = (F(-55, 36), F(-27, 20), F(5, 9))


def val(x, p=2):
    if not x:
        return math.inf
    a, b = F(x).numerator, F(x).denominator
    w = 0
    while a % p == 0:
        a //= p
        w += 1
    while b % p == 0:
        b //= p
        w -= 1
    return w


def red(x, m):
    return x.numerator * pow(x.denominator, -1, m) % m


def chord(L, R):
    if L is None or R is None:
        return R if L is None else L
    x, y = L
    w, z = R
    if x == w:
        if y == -z:
            return None
        slope = (3 * x * x + 1202 * x - 4469256) / (2 * y)
    else:
        slope = (z - y) / (w - x)
    t = slope * slope - 601 - x - w
    return t, slope * (x - t) - y


def mul(h, point):
    assert h >= 0
    acc = None
    for bit in bin(h)[2:]:
        acc = chord(acc, acc)
        if bit == "1":
            acc = chord(acc, point)
    return acc


def parameter(h, p):
    x, y = mul(h, P)
    return val(x, p) - val(y, p)


if not __debug__:
    raise RuntimeError("Enable assertion checks.")

A_CLASSES = ({3, 9, 15, 33, 39, 45}, {17, 23, 29, 35, 41, 47}, {1, 7, 13, 19, 25, 31})
B_CLASSES = ({5, 7}, {1, 3}, {9, 11})


def vector(h):
    """Nine bits in the original orientation, without replacing h by -h."""
    if abs(h) < 3 or h % 2 == 0:
        raise ValueError("use an odd index of absolute value at least three")
    out = []
    for k in range(3):
        a, b = h % 48 in A_CLASSES[k], h % 12 in B_CLASSES[k]
        c = k == 0 and h % 5 in (1, 4)
        d = k == 0 and h % 3 != 0
        out.extend((a ^ c ^ d, 1 ^ b ^ c ^ d, b ^ (k == 0) ^ c))
    return tuple(map(int, out))


def periods():
    for x, y in (P, S):
        assert y * y == (x + 2673) * (x - 972) * (x - 1100)
    assert mul(3, S) is None
    for p, h, n in [
        (2, 6, 2),
        (2, 12, 3),
        (2, 48, 5),
        (5, 10, 2),
        (7, 6, 2),
        (11, 4, 1),
    ]:
        assert parameter(h, p) == n and val(mul(h, P)[0], p) == -2 * n
    for h in range(1, 48, 2):
        point = mul(h, P)
        for k in (0, 1, 2):
            x, y = chord(point, mul(k, S))
            u = x / 1485
            w = val(u)
            assert w == -2 or w >= 5
            if w == -2:
                assert red(4 * u, 8) == 1
            if k == 0:
                assert (w == -2) == (h % 3 == 0)
            assert val(y, 2) == (-3 if w == -2 else 2)
            assert (w == -2 and red(4 * u, 32) != 17) == (h in A_CLASSES[k])
            assert (w == 5) == (h % 12 in B_CLASSES[k])
    for h in (1, 3, 5, 7, 9):
        x, y = mul(h, P)
        assert val(x, 5) >= 2 and val(y, 5) >= 1
        assert (val(x, 5) >= 3) == (h % 5 in (1, 4))
    x, y = mul(3, P)
    assert min(val(x, 7), val(y, 7)) >= 0
    assert min(val(x / 1485 - t, 7) for t in anchors[1:]) >= 2
    assert val(P[1], 11) == 1
    print("Formal increments and residue classes for all shifts verified.")


def distribution():
    rows = [vector(h) for h in range(3, 242, 2)]
    assert len(set(rows)) == 22
    assert all(rows != rows[t:] + rows[:t] for t in range(1, 120))
    assert Counter(map(sum, rows)) == {2: 12, 3: 12, 4: 42, 5: 54}
    for h, row in zip(range(3, 242, 2), rows):
        assert vector(-h) == row[:3] + row[6:] + row[3:6]
        assert row[4] + row[5] == row[7] + row[8] == 1
    print(
        "Least even period 240, 22 signatures, odd entries and frequencies:",
        sorted(Counter(map(sum, rows)).items()),
    )
    print("Column sums:", list(map(sum, zip(*rows))))


# Local arithmetic over the integers modulo 2^N.
N = 72
M = 2**N
ZERO = (0, 0, 0, 0)
ONE = (1, 0, 0, 0)
PI = (0, 1, 0, 0)


def rat(a, b):
    return a * pow(b, -1, M) % M


def root(t):
    assert t % 8 == 1
    x = 1
    for m in range(3, N):
        if (x * x - t) >> m & 1:
            x += 1 << (m - 1)
    assert (x * x - t) % M == 0
    return x  # Used only after multiplication by 4.


def v2(n):
    n %= M
    return (n & -n).bit_length() - 1 if n else N


def scale(x, k):
    return tuple((a * k) % M for a in x)


def add(x, y):
    return tuple((a + b) % M for a, b in zip(x, y))


def sub(x, y):
    return tuple((a - b) % M for a, b in zip(x, y))


def mul02(x, y):
    # Basis 1, pi, omega, pi*omega. pi^2=2, omega^2=-omega-3.
    a, b, c, d = x
    A, B, C, D = y
    h, i = c * C + 2 * d * D, c * D + d * C
    return (
        (a * A + 2 * b * B - 3 * h) % M,
        (a * B + b * A - 3 * i) % M,
        (a * C + c * A + 2 * (b * D + d * B) - h) % M,
        (a * D + d * A + b * C + c * B - i) % M,
    )


def mul03(x, y):
    # Power basis. pi^4=4*pi^3-14*pi^2+20*pi-10.
    a, b, c, d = x
    A, B, C, D = y
    h = d * D
    i = c * D + d * C + 4 * h
    j = b * D + c * C + d * B - 14 * h + 4 * i
    return (
        (a * A - 10 * j) % M,
        (a * B + b * A + 20 * j - 10 * i) % M,
        (a * C + c * A + b * B - 14 * j + 20 * i - 10 * h) % M,
        (a * D + d * A + b * C + c * B + 4 * j - 14 * i + 20 * h) % M,
    )


class Dyadic:
    def __init__(self, j):
        assert j in (2, 3)
        m = self.mul = mul02 if j == 2 else mul03
        if j == 2:
            self.e, self.weights = 2, (0, 1, 0, 1)
            self.inv = PI  # 2/pi
            r = scale(PI, 4 * root(rat(-1, 343)))
            s2 = (1, 0, 2, 0)
            self.d, self.e0, self.f4 = rat(20, 9), rat(-32, 343), -11
        else:
            self.e, self.weights = 4, (0, 1, 2, 3)
            self.inv = scale((20, -14, 4, -1), rat(1, 5))
            y = sub(PI, ONE)
            r = scale(add(m(m(y, y), y), scale(y, 7)), rat(-4, 27))
            s2 = sub(scale(ONE, -4), m(y, y))
            self.d, self.e0, self.f4 = 0, rat(-32, 243), 15
        self.a, self.b = rat(-55, 9), rat(-27, 5)
        assert m(r, r) == scale(ONE, self.e0)
        assert m(s2, s2) == scale(ONE, self.f4)
        assert m(PI, self.inv) == scale(ONE, 2)
        self.rs2 = m(r, s2)
        self.c = scale(m(sub(ONE, r), sub(scale(ONE, 2), s2)), self.a - self.d)
        self.c2 = m(self.c, self.c)
        self.depth = 2 * self.e + 1
        self.moduli = [
            2 ** ((self.depth - w + self.e - 1) // self.e) for w in self.weights
        ]
        self.square_classes()

    def value(self, x):
        return min(v2(a) * self.e + w for a, w in zip(x, self.weights))

    def reduce(self, x):
        return tuple(a % b for a, b in zip(x, self.moduli))

    def square_classes(self):
        units = [x for x in product(*map(range, self.moduli)) if not self.value(x)]
        squares = {self.reduce(self.mul(x, x)) for x in units}
        idx, reps = {}, []
        for u in [ONE] + units:
            if u in idx:
                continue
            for z in squares:
                v = self.reduce(self.mul(u, z))
                assert v not in idx
                idx[v] = len(reps)
            reps.append(u)
        assert len(reps) == 32 and len(idx) == len(units)
        self.idx = idx
        self.table = {
            (i, j): idx[self.reduce(self.mul(x, y))]
            for i, x in enumerate(reps)
            for j, y in enumerate(reps)
        }

    def cls(self, x):
        n = self.value(x)
        # Discard a square 2^(2q), then divide by pi a further r times.
        q, r = divmod(n, 2 * self.e)
        assert 2 * q + r + 3 <= N
        u = tuple(a >> (2 * q) for a in x)
        for _ in range(r):
            u = self.mul(u, self.inv)
            assert all(a % 2 == 0 for a in u)
            u = tuple(a >> 1 for a in u)
        return 32 * (n % 2) + self.idx[self.reduce(u)]

    def combine(self, x, y):
        return ((x ^ y) & 32) + self.table[x & 31, y & 31]

    def curves(self, u):
        h, g = u - self.d, u - self.a
        a = scale(self.mul(self.c, sub(scale(self.rs2, h), scale(ONE, 2 * g))), -2)
        b = scale(self.c2, (self.e0 * h - g) * (self.f4 * h - 4 * g))
        return (a, b), (scale(a, -2), sub(self.mul(a, a), scale(b, 4)))

    def check(self, u, n, left, right):
        assert len(left) + len(right) == 6
        samples = [self.curves(u + t * (1 << n)) for t in range(3)]
        for i, points in enumerate((left, right)):
            span = {0}
            for data in points:
                assert len(data) == 4 and all(isinstance(t, int) for t in data)
                x = tuple(data)
                zs = [
                    add(self.mul(add(A, x), x), B) for A, B in (z[i] for z in samples)
                ]
                target = self.value(zs[0]) + self.depth
                assert target <= N * self.e
                assert all(self.value(sub(t, zs[0])) >= target for t in zs[1:])
                c = self.cls(zs[0])
                assert x == ZERO or c == self.cls(x)
                assert c not in span
                span.update({self.combine(c, t) for t in span})


def verify():
    data = json.loads((Path(__file__).parent / "data/nine.json").read_text())
    assert len(data) == 354
    for j in (2, 3):
        field = Dyadic(j)
        covered, counts = set(), Counter()
        for row, u, n, left, right in data:
            if row != j:
                continue
            assert 0 <= u < 2**n and n <= 16
            assert (u % 8 == 1 and n >= 3) or (u % 256 == 128 and n >= 8)
            disk = range(u, 65536, 1 << n)
            assert covered.isdisjoint(disk)
            covered.update(disk)
            field.check(u, n, left, right)
            assert len(right) % 2 == (u % 8 == 1)
            counts[len(right)] += 1
        assert covered == {
            v
            for v in range(65536)
            if (v % 8 == 1 or v % 256 == 128)
            and (v - field.a) % 2048
            and (v - field.b) % 2048
        }
        wanted = {1: 48, 2: 9, 3: 65, 5: 50} if j == 2 else {1: 32, 3: 102, 4: 4, 5: 44}
        assert counts == wanted
        print(
            f"K_0{j}: {sum(counts.values())} disks, {len(covered)} residues,",
            "dimensions and frequencies:",
            sorted(counts.items()),
        )


if __name__ == "__main__":
    periods()
    verify()
    distribution()
