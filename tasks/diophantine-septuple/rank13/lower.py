"""Three independent points by reduction and elementary linear algebra."""

from sage.all import QQ, GF, EllipticCurve, matrix
from model import K, r, s, a0, d0, A, B, c, left, outer

E = EllipticCurve(K, [0, A, 0, B, 0])
points = []


def positive(z):
    return z if next(x for x in z.list() if x) > 0 else -z


for h in [0, outer(13)[0], outer(13)[2]]:
    t = ((1 + a0 * QQ(h)) / (1 + d0 * QQ(h))).sqrt()
    choices = [
        v for v in (t, -t) if ((v - r) * (v - s) / ((1 - r) * (1 - s))).is_square()
    ]
    assert len(choices) == 1
    x = c * left * (choices[0] - s) / (choices[0] - r)
    y = positive((x * (x * x + A * x + B)).sqrt())
    points.append(E(x, y))
rows = []
free = False
for p, root, order in [
    (103, 87, 112),
    (139, 128, 140),
    (139, 56, 140),
    (211, 171, 220),
]:
    z = GF(p)(root)
    f = K.defining_polynomial().change_ring(GF(p))
    assert f(z) == 0 and f.derivative()(z) != 0

    def red(u):
        return sum(GF(p)(x) * z**i for i, x in enumerate(u.list()))

    assert red(E.discriminant())
    C = EllipticCurve(GF(p), [0, red(A), 0, red(B), 0])
    n = C.cardinality()
    assert n == order
    if n % 5:
        print("No rational 5-torsion", p, int(z), n)
        free = True
        continue
    assert n % 25 != 0
    images = [(n // 5) * C(red(t[0]), red(t[1])) for t in points]
    base = images[0]
    assert base and not 5 * base
    row = [next(i for i in range(5) if i * base == t) for t in images]
    print("Reduction", p, int(z), n, row)
    rows.append(row)
assert free and len(rows) == 3
M = matrix(GF(5), rows)
assert M.det()
print("Determinant modulo 5", M.det())
