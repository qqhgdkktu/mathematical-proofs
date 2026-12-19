"""Quartic logarithm tests modulo p^2 using two integral coordinates.

Run once per prime in a fresh process. For nonsplit places the coefficient
ring is (Z/p^2)[i] with i^2=-1. Division requires a unit.
"""

from marks import model, marker
from orbit import F, outer, red
from itertools import combinations, product
from functools import lru_cache
import sys

if len(sys.argv) != 2 or sys.argv[1] not in ("83", "103"):
    raise SystemExit("usage: python3 logarithms.py 83|103")
p = int(sys.argv[1])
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


def cubic(r, s, g, v, z):
    D = (1 - r) * (1 - s) * (1 - g)
    a = -2 * D * (r * s - g)
    b = D * D * (r * r - g) * (s * s - g)
    (b * (a * a - 4 * b)).inv()
    x = D * (r * r - g) * (v - s) / (v - r)
    y = D * D * (r * r - g) * (r - s) * z / ((v - r) * (v - r))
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
    g = (u[k] - a) / (u[k] - d)
    R = []
    for mark in [-1] + [z for z in range(3) if z != k]:
        v, (c0, c1, c2, c3) = marks[mark + 1]
        assert (
            red(v * v - g, p)
            and red(1 - g, p)
            and red(v * v - e, p)
            and red(v * v - f, p)
        )
        assert (v * v - g) / (1 - g) == (1 + u[k] * ([F(0), *u][mark + 1])) / (
            1 + d * ([F(0), *u][mark + 1])
        )
        H = root((v * v - g) / (1 - g))
        # One global sign, chosen from the power-basis coefficients, before embedding.
        if next(red(x, p) for x in (c0, c1, c2, c3) if red(x, p)) > p // 2:
            H = -H
        assert H.y == 0
        R.append(
            flat(
                [
                    cubic(r, s, Z(g), Z(v), (c0 + c1 * r + c2 * s + c3 * r * s) * H)
                    for r, s in pt
                ]
            )
        )
    T = flat([Z(1).small() for _ in pt])
    C = flat(
        [(-(1 / (1 - r) + 1 / (1 - s) + 2 / (1 - Z(g))) / 4).small() for r, s in pt]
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
    R1, T1, C1 = get(b + 8, i, j, k)
    assert C1 == C and T1 == T
    R2, T2, C2 = get(b + 16, i, j, k)
    RN, TN, CN = get(b - 8, i, j, k)
    assert (TN, CN) == (T, C)
    assert all(
        (a - 2 * d + c) % p == 0
        for u, v, w in zip(RN, R, R1)
        for a, d, c in zip(u, v, w)
    )
    assert C2 == C and T2 == T
    assert all(
        (a - 2 * d + c) % p == 0
        for u, v, w in zip(R, R1, R2)
        for a, d, c in zip(u, v, w)
    )
    # The point over u0 has the same branch as the point over zero in the first case.
    if b == 1:
        for h in (1, 9, 17):
            v, coeff = data(h, i, j)[5][1]
            assert red(v, p) == 1 and red(coeff[0], p) in (1, p - 1)
            assert all(red(w, p) == 0 for w in coeff[1:])

    if (i, j, k) == (0, 1, 1):
        print(
            "input",
            b,
            "L",
            R,
            "delta",
            [[(a - c) % p for a, c in zip(x, y)] for x, y in zip(R1, R)],
            "T",
            T,
            "C",
            C,
        )

    def run(n):
        Q = [[(v + n * (w - v)) % p for v, w in zip(x, y)] for x, y in zip(R, R1)]
        if b == 1:
            assert k and R[0] == R[1] and det(Q + [T]) == 0
            return det([Q[0], Q[2], T, C])
        return det(Q + [T])

    return [run(n) for n in range(p)]


def main():
    pairs = list(combinations(range(4), 2))
    if p == 83:
        for i, j in pairs:
            R, T, C = get(13, i, j, 0)
            v = det(R + [T])
            assert v
            print("h=13 pair", i, j, "k=0 det", v)
        return
    counts = {b: [0] * p for b in (1, 5)}
    for i, j in pairs:
        for k in (1, 2):
            for b in (1, 5):
                V = scan(i, j, k, b)
                zeros = [n for n, val in enumerate(V) if not val]
                if b == 5:
                    assert V[1] != 0
                if (i, j, k) == (0, 1, 1):
                    assert not zeros
                    expected = [
                        70 if b == 1 else (5 + 26 * n + 90 * n * n + 28 * n**3) % p
                        for n in range(p)
                    ]
                    assert V == expected
                counts[b] = [x + int(y != 0) for x, y in zip(counts[b], V)]
                print("pair", i, j, "k", k, "b", b, "zeros", zeros, "det(1)", V[1])
    for b, values in counts.items():
        print(
            "h =",
            b,
            "+ 8n",
            "histogram",
            {r: values.count(r) for r in sorted(set(values))},
        )
        assert set(n for n, v in enumerate(values) if v < 10) == (
            {9} if b == 5 else set()
        )
        assert min(values) == (8 if b == 5 else 10)
    assert counts[5][1] == 12
    print("h=13 all 12 determinants at 103 are nonzero")


if __name__ == "__main__":
    main()
