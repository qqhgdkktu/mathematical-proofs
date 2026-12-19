"""Logarithms mod 103^2, including the smooth parts of nodal fibres.

The quadratic ring and direct addition formulas extend the modular test in
../quartic13/logarithms.py. The independent computation uses a different
group algorithm. The candidate's abscissa is fixed by sieve.py.
"""

from functools import lru_cache
from itertools import combinations, product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "quartic13"))
from marks import model, marker
from orbit import F, outer, red

p = 103
m = p * p


class Bad(Exception):
    pass


class Z:
    __slots__ = ("x", "y")

    def __init__(self, x, y=0):
        if isinstance(x, F):
            x = red(x, m)
        self.x = x % m
        self.y = y % m

    def __eq__(self, b):
        if not isinstance(b, Z):
            b = Z(b)
        return self.x == b.x and self.y == b.y

    def __neg__(self):
        return Z(-self.x, -self.y)

    def __add__(self, b):
        if not isinstance(b, Z):
            b = Z(b)
        return Z(self.x + b.x, self.y + b.y)

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return (-self) + b

    def __mul__(self, b):
        if not isinstance(b, Z):
            b = Z(b)
        return Z(self.x * b.x - self.y * b.y, self.y * b.x + self.x * b.y)

    __rmul__ = __mul__

    def inv(self):
        norm = (self.x * self.x + self.y * self.y) % m
        if norm % p == 0:
            raise Bad("zero")
        g = pow(norm, -1, m)
        return Z(self.x * g, -self.y * g)

    def __truediv__(self, b):
        if not isinstance(b, Z):
            b = Z(b)
        return self * b.inv()

    def __rtruediv__(self, b):
        return self.inv() * b

    def __repr__(self):
        return str((self.x, self.y))

    def small(self):
        return self.x % p, self.y % p

    def divp(self):
        assert self.small() == (0, 0)
        return self.x // p, self.y // p


def root(x):
    assert p % 4 == 3
    a = red(x, m)
    if not a % p:
        raise Bad("root")
    y = pow(a, (p + 1) // 4, p)
    v = 1 if (y * y - a) % p == 0 else -1
    y = (y + (v * a - y * y) * pow(2 * y, -1, m)) % m
    z = Z(y) if v == 1 else Z(0, y)
    assert z * z == a
    return z


def places(e, f):
    r, s = root(e), root(f)
    if not (r.y or s.y):
        return tuple(product((r, -r), (s, -s)))
    if r.y:
        return ((r, s), (r, -s))
    return ((r, s), (-r, s))


def add(Q, R, A, B):
    x, y = Q
    u, v = R
    slope = (3 * x * x + 2 * A * x + B) / (2 * y) if Q == R else (v - y) / (u - x)
    X = slope * slope - A - x - u
    return X, slope * (x - X) - y


@lru_cache(None)
def order(P, a, b):
    # Stop at [n-1]P=-P. Only residue coordinates enter the comparisons.
    A, B = Z(*a), Z(*b)
    Q = Z(*P[0]), Z(*P[1])
    R = Q
    for k in range(2, (p + 1) ** 2 + 1):
        R = add(R, Q, A, B)
        if R[0].small() == Q[0].small():
            assert R[1].small() == (-Q[1]).small()
            return k + 1
    raise ValueError


def logarithm(Q, A, B, D):
    x, y = Q
    assert y * y == x * (x * x + A * x + B)
    if y.small() == (0, 0):
        raise Bad("y")
    n = order((x.small(), y.small()), A.small(), B.small())
    if not n % p:
        raise Bad("anomalous")
    R = Q
    for bit in bin(n - 1)[3:]:
        R = add(R, R, A, B)
        if bit == "1":
            R = add(R, Q, A, B)
    X, Y = R
    assert X.small() == x.small() and Y.small() == (-y).small()
    # The reciprocal chord slope is the formal parameter modulo p^2.
    return (-2 * D * (X - x) / (Y - y) / n).divp()


def cubic(r, s, g, h, v, z, nodal):
    D = (1 - r) * (1 - s) * (h - g)
    a = -2 * D * (r * s * h - g)
    b = D * D * (r * r * h - g) * (s * s * h - g)
    # The discriminant may vanish modulo 103, but no mark is a node.
    x = D * (r * r * h - g) * (v - s) / (v - r)
    y = D * D * (r * r * h - g) * (r - s) * z / ((v - r) * (v - r))
    y.inv()
    x.inv()
    D.inv()
    if nodal:
        assert (b * (a * a - 4 * b)).small() == (0, 0) and a.small() != (0, 0)
    else:
        (b * (a * a - 4 * b)).inv()
    return logarithm((x, y), a, b, D)


def flat(T):
    if len(T) == 4:
        assert not any(b for a, b in T)
        return [a for a, b in T]
    return [v for a in T for v in a]


@lru_cache(None)
def data(h, i, j):
    u = outer(h)
    a, d, e, f = model(i, j)
    marks = [marker(x, a, d, e, f) for x in [F(0), *u]]
    pt = places(e, f)
    return u, a, d, e, f, marks, pt


def get(h, i, j, k):
    # Entries 0,1,2 index the three outer elements. Omit k from the marked points.
    u, a, d, e, f, marks, pt = data(h, i, j)
    g, den = u[k] - a, u[k] - d
    R = []
    for mark in [-1] + [z for z in range(3) if z != k]:
        v, (c0, c1, c2, c3) = marks[mark + 1]
        assert (
            red(v * v * den - g, p)
            and red(den - g, p)
            and red(v * v - e, p)
            and red(v * v - f, p)
        )
        assert (v * v * den - g) / (den - g) == (1 + u[k] * ([F(0), *u][mark + 1])) / (
            1 + d * ([F(0), *u][mark + 1])
        )
        H = root((v * v * den - g) / (den - g))
        # One global sign, chosen from the power-basis coefficients, before embedding.
        if next(red(x, p) for x in (c0, c1, c2, c3) if red(x, p)) > p // 2:
            H = -H
        assert H.y == 0
        R.append(
            flat(
                [
                    cubic(
                        r,
                        s,
                        Z(g),
                        Z(den),
                        Z(v),
                        (c0 + c1 * r + c2 * s + c3 * r * s) * H,
                        k == 0,
                    )
                    for r, s in pt
                ]
            )
        )
    T = flat([Z(1).small() for _ in pt])
    C = flat(
        [
            (-(1 / (1 - r) + 1 / (1 - s) + 2 * Z(den) / (Z(den) - Z(g))) / 4).small()
            for r, s in pt
        ]
    )
    return R, T, C


def det(rows):
    rows = [list(r) for r in rows]
    ans = 1
    for i in range(len(rows)):
        pivot_row = next((k for k in range(i, len(rows)) if rows[k][i] % p), None)
        if pivot_row is None:
            return 0
        if pivot_row != i:
            rows[i], rows[pivot_row] = rows[pivot_row], rows[i]
            ans *= -1
        pivot = rows[i][i]
        ans = ans * pivot % p
        for k in range(i + 1, len(rows)):
            c = -rows[k][i] * pow(pivot, -1, p)
            rows[k] = [(x + c * y) % p for x, y in zip(rows[k], rows[i])]
    return ans


def scan(i, j, k, b):
    R, T, C = get(b, i, j, k)
    S, T1, C1 = get(b + 8, i, j, k)
    assert (T, C) == (T1, C1)
    assert (k == 0) == (red(outer(b)[k], p) == 0)

    def rows(n):
        return [[(x + n * (y - x)) % p for x, y in zip(r, s)] for r, s in zip(R, S)]

    for n in (-1, 2, 3):
        assert get(b + 8 * n, i, j, k) == (rows(n), T, C)

    def test(n):
        A = rows(n)
        if k and b == 1:
            return det([A[0], A[2], T, C])
        return det(A + [T])

    values = [test(n) for n in range(p)]
    zeros = [b + 8 * n for n, v in enumerate(values) if not v]
    if k == 0:
        print(f"{i}{j} h={b}+8n nodal values at 0,1,2,3:", values[:4])
    return zeros


def main():
    from auxiliary_data import expected

    count = 0
    for i, j in combinations(range(4), 2):
        for k in range(3):
            zeros = sorted(scan(i, j, k, 1) + scan(i, j, k, 5))
            assert zeros == expected[f"{i}{j}"][k], (i, j, k, zeros)
            print(f"{i}{j} k={k}:", zeros)
            count += len(zeros)
    assert count == 46
    print("18 labels, 206 classes per label, 46 singular tests modulo 824")


if __name__ == "__main__":
    main()
