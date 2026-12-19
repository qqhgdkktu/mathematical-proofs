"""The outer marked sections differ by a double; the generic 2-index is two.

Run with SageMath's Python. This script uses no repository imports. The
function-field and specialization arguments are in the accompanying text.
"""

from functools import lru_cache
from itertools import combinations, product
from sage.all import (
    QQ,
    GF,
    EllipticCurve,
    NumberField,
    PolynomialRing,
    matrix,
    prime_range,
)

if not __debug__:
    raise RuntimeError("Enable assertion checks.")

E0 = EllipticCurve(QQ, [0, 601, 0, -4469256, 2857971600])
P = E0(0, 53460)
S = E0(1296, 15876)
assert 3 * S == 0
T = [QQ(t) for t in ("-55/36", "-27/20", "5/9", "0")]
pairs = list(combinations(range(4), 2))
products = [
    QQ(t) for t in ("-325/1323", "13/98", "-13/108", "-27/50", "49/100", "-49/54")
]


def value(h, k):
    return (h * P + k * S)[0] / 1485


@lru_cache(None)
def prepare(i, j):
    a, d = T[i], T[j]
    b, c = [z for z in T if z not in (a, d)]
    e, f = [(z - a) / (z - d) for z in (b, c)]
    X = PolynomialRing(QQ, "X").gen()
    K = NumberField((X**2 - e - f) ** 2 - 4 * e * f, "t")
    t = K.gen()
    r = (t + (e - f) / t) / 2
    s = t - r
    assert r**2 == e and s**2 == f and K.degree() == 4
    assert not K((1 - e) * (1 - f)).is_square()
    return a, b, d, e, f, K, r, s


def marker(i, j, xi):
    a, b, d, e, f, K, r, s = prepare(i, j)
    v2 = (1 + a * xi) / (1 + d * xi)
    assert v2.is_square() and v2
    vs = [
        v
        for v in (v2.sqrt(), -v2.sqrt())
        if ((v - r) * (v - s) / ((1 - r) * (1 - s))).is_square()
    ]
    assert len(vs) == 1
    return vs[0]


def rational_identities():
    R = PolynomialRing(QQ, "u").fraction_field()
    u = R.gen()
    X = 1485 * u
    F = (X + 2673) * (X - 972) * (X - 1100)
    z = ((F + 15876**2) / (X - 1296) ** 2 - 601 - X - 1296) / 1485
    sum_x = 2 * z
    prod_x = z**2 - 4 * 15876**2 * F / (1485**2 * (X - 1296) ** 4)
    H = [
        (165 * u + 52) / (495 * u - 432),
        (245 * u - 588) / (1375 * u - 1200),
        (735 * u - 392) / (495 * u - 432),
        R(1),
        (720 * u**2 + 847 * u - 720) / (825 * u - 720),
    ]
    for d, h in zip(T + [u], H):
        assert h**2 == 1 + d * sum_x + d**2 * prod_x
    ratios = [
        1,
        1,
        4 * (1 + T[2] * u),
        1,
        QQ(324) / 49 * (1 + T[2] * u),
        QQ(16) / 49 * (1 + T[1] * u),
    ]
    for pair, c0, want in zip(pairs, products, ratios):
        i, j = pair
        a, b, d, e, f, K, r, s = prepare(i, j)
        v1, v2 = [marker(i, j, value(1, k)) for k in (1, -1)]
        assert v1 * v2 == c0
        sign = -1 if i == 2 or j == 2 else 1
        V = sign * H[i] / H[j]
        assert V(0) == c0
        left_sign = 1 if j == 3 else -1
        right_sign = 1 if j == 3 or pair == (0, 1) else -1
        g = (u - a) / (u - d)
        left = (V - e) / (1 - e) + left_sign * H[T.index(b)] / H[j]
        right = (V - g) / (1 - g) + right_sign * H[4] / H[j]
        assert left and right and right == R(want) * left
        p1, p2 = [marker(i, j, value(5, k)) for k in (1, -1)]
        assert V(value(5, 0)) == p1 * p2
        print("identity", i, j, "V(0)", c0, "signs", sign, left_sign, right_sign)
    print("All five product identities and all six ratios are exact.")


def specialize(i, j):
    """Specialize at U=P, so u=z(5P) and xi_±=z(5P±S)."""
    a, b, d, e, f, K, r, s = prepare(i, j)
    u = value(5, 0)
    G, H = u - a, u - d
    g = G / H
    D = (1 - r) * (1 - s) * (H - G)
    A = -2 * D * (H * r * s - G)
    B = D**2 * (e * H - G) * (f * H - G)
    E = EllipticCurve(K, [0, A, 0, B, 0])
    assert E.discriminant() and not K(g).is_square()
    marks, vs = [], []
    for xi in [QQ(0), value(5, 1), value(5, -1)]:
        v = marker(i, j, xi)
        vs.append(v)
        Z2 = (v - r) * (v - s) * (H * v * v - G) / D
        assert Z2.is_square() and Z2
        Z = Z2.sqrt()
        if next(q for q in Z.list() if q) < 0:
            Z = -Z
        x = D * (e * H - G) * (v - s) / (v - r)
        y = D**2 * (e * H - G) * (r - s) * Z / (v - r) ** 2
        marks.append(E(x, y))
    assert vs[0] == 1
    P0, P1, P2 = marks
    target = P1 - P2
    assert target and target[1]
    X = PolynomialRing(K, "X").gen()
    quartic = (X**2 - B) ** 2 - 4 * target[0] * X * (X**2 + A * X + B)
    halves = []
    for x in quartic.roots(multiplicities=False):
        y2 = x * (x**2 + A * x + B)
        if not y2.is_square():
            continue
        Q = E(x, y2.sqrt())
        if 2 * Q != target:
            Q = -Q
        assert 2 * Q == target
        halves.append(Q)
    T0 = E(0, 0)
    assert len(halves) == 2 and halves[1] - halves[0] == T0
    # A sign change on one outer point only changes a half by a marked
    # point, sign and possibly T0. Verify the four target identities too.
    Q = min(halves, key=lambda pt: tuple(pt[0].list()))
    assert 2 * (Q + P2) == P1 + P2
    assert 2 * (-Q) == -P1 + P2 and 2 * (-Q - P2) == -P1 - P2
    return [P0, P1, Q, T0], vs[1:]


def finite_certificate(i, j, points):
    a, b, d, e, f, K, r, s = prepare(i, j)
    E = points[0].curve()
    coords = [E.a2(), E.a4(), *[Q[0] for Q in points]]
    rows = []
    witness = []
    for p in prime_range(13, 501):
        k = GF(p)
        if not all(k(t).is_square() for t in (e, f)):
            continue
        if any(c.denominator() % p == 0 for x in coords for c in x.list()):
            continue
        for er, es in product((1, -1), repeat=2):

            def pos(w):
                t = k(w).sqrt()
                return min((t, -t), key=int)

            R, S0 = er * pos(e), es * pos(f)
            t = R + S0
            poly = K.defining_polynomial().change_ring(k)
            assert poly(t) == 0 and poly.derivative()(t)

            def red(x):
                return x.polynomial().change_ring(k)(t)

            assert red(r) == R and red(s) == S0
            A, B, *xs = [red(x) for x in coords]
            if not B * (A * A - 4 * B):
                continue
            assert all((x * (x * x + A * x + B)).is_square() for x in xs)
            for lam in k:
                if lam * (lam * lam + A * lam + B):
                    continue
                values = [
                    x - lam if x != lam else 3 * x * x + 2 * A * x + B for x in xs
                ]
                assert all(values)
                row = [int(not v.is_square()) for v in values]
                if matrix(GF(2), [*rows, row]).rank() > len(rows):
                    rows.append(row)
                    witness.append(
                        (int(p), int(R), int(S0), int(lam), "".join(map(str, row)))
                    )
                    if len(rows) == 4:
                        assert matrix(GF(2), rows).det() == 1
                        return witness
    raise AssertionError("insufficient reductions")


if __name__ == "__main__":
    rational_identities()
    for i, j in pairs:
        pts, signs = specialize(i, j)
        print("pair", i, j, "signed v", *signs)
        print("witnesses (p,r,s,root,row)", finite_certificate(i, j, pts), flush=True)
    print("Six specializations at 5P, four independent mod-2 classes in each.")
