"""Recompute the supplementary determinants with division polynomials.

Only residue-ring arithmetic is used. Work in a quadratic unramified
extension of Z/p² and reduce projective [N]Q via its formal parameter.
The roots of the rational radicands use a single sign in all embeddings.
"""

from functools import cache
from itertools import product, permutations
from pathlib import Path
import csv
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "quartic13"))
from orbit import prime, mul, point, P

if not __debug__:
    raise RuntimeError("Enable assertion checks.")


class Ring:
    __slots__ = ("x", "y")

    def __init__(self, x=0, y=0):
        self.x = x % M
        self.y = y % M

    def __eq__(self, b):
        if isinstance(b, int):
            b = Ring(b)
        return self.x == b.x and self.y == b.y

    def __add__(self, b):
        if isinstance(b, int):
            return Ring(self.x + b, self.y)
        return Ring(self.x + b.x, self.y + b.y)

    __radd__ = __add__

    def __neg__(self):
        return Ring(-self.x, -self.y)

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return b + (-self)

    def __mul__(self, b):
        if isinstance(b, int):
            return Ring(self.x * b, self.y * b)
        return Ring(self.x * b.x + D * self.y * b.y, self.x * b.y + self.y * b.x)

    __rmul__ = __mul__

    def __pow__(self, n):
        if n == 0:
            return Ring(1)
        if n == 1:
            return self
        assert n > 0
        a = self ** (n // 2)
        return a * a if n % 2 == 0 else a * a * self

    def inv(self):
        return pow(self.x * self.x - D * self.y * self.y, -1, M) * Ring(self.x, -self.y)

    def __truediv__(self, b):
        return self * (pow(b, -1, M) if isinstance(b, int) else b.inv())

    def __rtruediv__(self, b):
        return b * self.inv()

    def residue(self):
        return self.x % p, self.y % p

    def divp(self):
        assert self.residue() == (0, 0)
        return Ring(self.x // p, self.y // p)


def leg(a):
    return pow(a, (p - 1) // 2, p)


def sqrt(a):
    # Tonelli-Shanks, followed by one Newton step.
    assert not a.y and a.x % p
    pure = leg(a.x) != 1
    w = a.x * pow(D, -1, M) % M if pure else a.x
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    t, c, y = pow(w, q, p), pow(D, q, p), pow(w, (q + 1) // 2, p)
    while t != 1:
        i = next(i for i in range(1, s) if pow(t, 2**i, p) == 1)
        b = pow(c, 2 ** (s - i - 1), p)
        t, c, y, s = t * b * b % p, b * b % p, y * b % p, i
    y = (y + (w - y * y) * pow(2 * y, -1, M)) % M
    z = Ring(0, y) if pure else Ring(y)
    assert z * z == a
    return z


def multiple(n, x, y, A, B, C):
    # y^2=x^3+Ax^2+Bx+C. Return weighted projective coordinates.
    b2, b4, b6, b8 = 4 * A, 2 * B, 4 * C, 4 * A * C - B * B
    assert y * y == x**3 + A * x**2 + B * x + C
    inv = (2 * y).inv()

    @cache
    def psi(j):
        if j == 0:
            return Ring(0)
        if j == 1:
            return Ring(1)
        if j == 2:
            return 2 * y
        if j == 3:
            return 3 * x**4 + b2 * x**3 + 3 * b4 * x**2 + 3 * b6 * x + b8
        if j == 4:
            return (
                2
                * y
                * (
                    2 * x**6
                    + b2 * x**5
                    + 5 * b4 * x**4
                    + 10 * b6 * x**3
                    + 10 * b8 * x**2
                    + (b2 * b8 - b4 * b6) * x
                    + b4 * b8
                    - b6 * b6
                )
            )
        k = j // 2
        if j % 2:
            return psi(k + 2) * psi(k) ** 3 - psi(k - 1) * psi(k + 1) ** 3
        return (
            psi(k) * inv * (psi(k + 2) * psi(k - 1) ** 2 - psi(k - 2) * psi(k + 1) ** 2)
        )

    assert n >= 2
    z = psi(n)
    X = x * z * z - psi(n + 1) * psi(n - 1)
    Y = (psi(n + 2) * psi(n - 1) ** 2 - psi(n - 2) * psi(n + 1) ** 2) * inv / 2
    assert Y * Y == X**3 + A * X**2 * z**2 + B * X * z**4 + C * z**6
    psi.cache_clear()
    return X, Y, z


def chord(Q, R):
    x, y = Q
    u, v = R
    m = (y - v) / (x - u)
    z = m * m - 601 - x - u
    return (z, m * (x - z) - y), lambda t: y + m * (t - x)


def orbit(h):
    x, y, z = multiple((h - 1) // 2, Ring(0), Ring(53460), 601, -4469256, 2857971600)
    A = (x / z**2, y / z**3)
    out = [(Ring(0), [Ring(1)] * 4)]
    for V in [A] + [chord(A, (Ring(1296), Ring(s)))[0] for s in (-15876, 15876)]:
        Q, L = chord(V, (Ring(0), Ring(53460)))
        W, J = chord(Q, V)
        t = W[0] / 1485
        row = [J(u) / L(u) for u in (972, 1100, -2673)] + [Ring(1)]
        assert all(w * w == 1 + a * t for a, w in zip(T, row))
        out.append((t, row))
    return out


def matrix(i, j, k, h, N):
    a, d = T[i], T[j]
    b, c = [m for m in range(4) if m not in (i, j)]
    e, f = [(T[m] - a) / (T[m] - d) for m in (b, c)]
    U = orbit(h)
    u = U[k + 1][0]
    g = (u - a) / (u - d)
    alpha, beta = sqrt(e), sqrt(f)
    columns = []
    for sr, ss in product((1, -1), repeat=2):
        r, s = sr * alpha, ss * beta
        d0 = (1 - r) * (1 - s) * (1 - g)
        A, B = -2 * d0 * (r * s - g), d0 * d0 * (e - g) * (f - g)
        (B * (A * A - 4 * B)).inv()
        col = []
        for ell, (t, Y) in enumerate(U):
            if ell == k + 1:
                continue
            v = Y[i] / Y[j]
            ce = (v - e) / (1 - e) + Y[b] / Y[j]
            cf = (v - f) / (1 - f) + Y[c] / Y[j]
            # One rational square root for the whole scalar factor.
            R = sqrt((1 + t * u) / ((1 + d * t) * ce * cf))
            assert R.y == 0
            Z = R * (ce + r * (v - 1) / (1 - e)) * (cf + s * (v - 1) / (1 - f)) / 2
            assert Z**2 * d0 == (v - r) * (v - s) * (v * v - g)
            x = d0 * (e - g) * (v - s) / (v - r)
            y = d0 * d0 * (e - g) * (r - s) * Z / (v - r) ** 2
            X, Y1, z = multiple(N, x, y, A, B, 0)
            assert z.residue() == (0, 0)
            col.append((2 * d0 * X * z / (N * Y1)).divp())
        columns.append(col + [Ring(1)])
    return columns


def determinant(A):
    v = Ring(0)
    for perm in permutations(range(4)):
        s = (-1) ** sum(a > b for t, a in enumerate(perm) for b in perm[t + 1 :])
        for row, j in zip(A, perm):
            s = s * row[j]
        v += s
    return Ring(*v.residue())


def check(q, h, i, j, k, period, N, c2, c1, c0):
    global p, M, D, T
    p, M = q, q * q
    assert prime(p) and N % p and 2472 % period == 0 and period % 4 == 0
    D = next(a for a in range(2, p) if leg(a) == p - 1)
    T = (-Ring(55) / 36, -Ring(27) / 20, Ring(5) / 9, Ring())
    assert mul(period // 2, point(P, p), p) is None
    scale = None
    for n in (1, 2, 3, 4):
        # Four samples uniquely specify the polynomial of degree at most three.
        v = determinant(matrix(i, j, k, h + n * period, N))
        value = (((n + c2) * n + c1) * n + c0) % p
        if scale is None:
            scale = v / value
            scale.inv()
        assert (v - scale * value).residue() == (0, 0)
    assert all((((n + c2) * n + c1) * n + c0) % p for n in range(p))


def main():
    with Path(__file__).with_name("exceptions.csv").open() as f:
        rows = list(csv.reader(f))[1:]
    for row in rows:
        check(*map(int, row))
    print(len(rows), "determinants, four samples each, exhaustive root checks")


if __name__ == "__main__":
    main()
