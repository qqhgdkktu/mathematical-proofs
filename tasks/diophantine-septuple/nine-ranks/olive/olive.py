"""Reconstruct the Croatian olive at rStation paper 125. Run with sage -python."""

from itertools import combinations
from sage.all import QQ, PolynomialRing, EllipticCurve

R = PolynomialRing(QQ, "k")
k = R.gen()
g = k**3 - 4 * k**2 - 16 * k + 32
f = k**4 - 2 * k**3 + 12 * k**2 - 96 * k + 128
q = (
    k**10
    - 16 * k**8
    + 64 * k**7
    - 320 * k**6
    + 4096 * k**4
    - 16384 * k**3
    + 53248 * k**2
    - 98304 * k
    + 65536
)
phi = (
    k**14
    + 48 * k**13
    - 160 * k**12
    + 640 * k**11
    - 3072 * k**10
    - 6144 * k**9
    + 151552 * k**8
    - 860160 * k**7
    + 3457024 * k**6
    - 13926400 * k**5
    + 47644672 * k**4
    - 108527616 * k**3
    + 147849216 * k**2
    - 109051904 * k
    + 33554432
)
a = -(k**2) * (3 * k - 4) ** 2 / ((k**2 - 4) * g)
m = (
    -(k - 4)
    * (3 * k - 4) ** 2
    * (k**3 + 2 * k**2 + 4 * k - 16)
    / (k**2 * (k**2 - 4) * g)
)
b = (k**6 - 2 * k**5 - 36 * k**4 + 64 * k**3 + 192 * k**2 - 640 * k + 512) / (
    4 * k**2 * (k**2 - 4) * (3 * k - 4)
)
h = (
    k**2
    * (k**2 - 4)
    * (k - 4)
    * (k**2 + 16)
    * (k**2 + 8 * k - 16)
    * g
    / (4 * (3 * k - 4) * q)
)
p = (
    (k + 2)
    * (k - 4)
    * (k**2 + 8 * k - 16)
    * (k**4 - 10 * k**3 + 28 * k**2 - 64 * k + 64)
    / (4 * k**2 * (k - 2) * (3 * k - 4) * g)
)
e = (
    -32
    * (k - 2) ** 2
    * (k**2 - 4 * k + 8)
    * (k**6 + 4 * k**5 + 16 * k**4 - 16 * k**3 - 384 * k + 512)
    / (k**6 * (k + 2) * (3 * k - 4) * g)
)
c = (k**2 - 4) * (k**3 - 12 * k**2 - 64 * k + 128) / (4 * (3 * k - 4) * g)
X = dict(enumerate((a, m, b, h, p, e, c), 1))
edges = list(combinations(X, 2))


def R4(a, b, c, d):
    return (a + b - c - d) ** 2 - 4 * (a * b + 1) * (c * d + 1)


def R5(a, b, c, d, e):
    return (a * b * c * d * e + 2 * a * b * c + a + b + c - d - e) ** 2 - 4 * (
        a * b + 1
    ) * (a * c + 1) * (b * c + 1) * (d * e + 1)


def failures(values):
    return [
        (i, j)
        for i, j in combinations(values, 2)
        if not (1 + values[i] * values[j]).is_square()
    ]


def roots(poly):
    return set(poly.roots(QQ, multiplicities=False))


def check():
    assert f.is_irreducible() and phi.is_irreducible() and f.gcd(phi) == 1
    assert R4(a, b, c, p) == R4(a, b, c, m) == R4(m, b, p, e) == R5(a, b, p, e, h) == 0
    assert (1 + e * c) * (k**3 * (3 * k - 4) * g) ** 2 == phi
    exceptional = set()
    for x in X.values():
        exceptional |= roots(x.denominator()) | roots(x.numerator())
    square, twisted, other = [], [], []
    for i, j in edges:
        exceptional |= roots((X[i] - X[j]).numerator())
        t = 1 + X[i] * X[j]
        if t.is_square():
            square.append((i, j))
        elif (t / f).is_square():
            twisted.append((i, j))
        else:
            other.append((i, j))
    print("square", square, "f times a square", twisted, "remaining", other)
    print("exceptional finite k", sorted(exceptional))
    assert exceptional == set([-4, -2, 0, QQ(4) / 3, 2, 4, 8])
    assert len(square) == 11 and len(twisted) == 9 and other == [(6, 7)]
    assert {(1, 2), (1, 3), (1, 5)}.issubset(twisted)
    assert a.numerator().degree() < a.denominator().degree()
    for r in sorted(exceptional):
        print(
            r,
            f(r).is_square(),
            phi(r).is_square(),
            "poles",
            [i for i in X if X[i].denominator()(r) == 0],
        )
    E = EllipticCurve(QQ, [-23, 78])
    G, T = E(-1, 10), E(-6, 0)
    for n in range(4, 17):
        for eps in range(2):
            u, v = (n * G + eps * T).xy()
            t = (2 * u + 46 - 4 * v) / (4 * u + 7)
            assert t not in exceptional and f(t) == (t * t - t + 2 - 2 * u) ** 2
            V = {i: x(t) for i, x in X.items()}
            assert len(set(V.values())) == 7 and all(V.values())
            bad = failures(V)
            if n == 4 or not bad:
                print("n,eps,k", n, eps, t, "tuple", list(V.values()), "failed", bad)
            assert bad == [(6, 7)]
    print("26 nondegenerate specializations tested, all 21 pairs each")


if __name__ == "__main__":
    check()
