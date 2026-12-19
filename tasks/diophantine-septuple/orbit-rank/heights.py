"""Finite equalities used in the height calculation, independent of halving.py.

The fiber, reflection and intersection arguments are in the text. Geometry
is not inferred from a bounded search or from numerical heights.
"""

from itertools import combinations
from sage.all import QQ, EllipticCurve, NumberField, PolynomialRing, matrix

if not __debug__:
    raise RuntimeError("Enable assertion checks.")

E = EllipticCurve(QQ, [0, 601, 0, -4469256, 2857971600])
S = E(1296, 15876)
assert S and 3 * S == 0
anchors = [QQ(t) for t in ("-55/36", "-27/20", "5/9", "0")]
branch = [-1 / t if t else None for t in anchors]
assert len(set(anchors + branch)) == 8

# In the difference of the two chord formulas the numerator is a
# nonzero constant times Y. Its finite zeros are simple; the pole at O
# has order three, while the denominator has a pole of order four.
R = PolynomialRing(QQ, ("X", "Y"))
X, Y = R.gens()
assert (Y - S[1]) ** 2 - (Y + S[1]) ** 2 == -4 * Y * S[1]
assert S[1] and S[0] / 1485 not in branch

shift = []
for t in branch:
    Q = E(1485 * t, 0) if t is not None else E(0)
    assert 2 * Q == 0 and Q + S == -(Q - S)
    assert (Q + S)[1] != 0
    shift.append((Q + S)[0] / 1485)
assert shift == [QQ(t) for t in ("-52/165", "12/5", "8/15", "48/55")]
assert not set(shift).intersection(anchors + branch)
print("z(T_theta + S):", shift)

x = PolynomialRing(QQ, "x").gen()
for i, j in combinations(range(4), 2):
    a, d = anchors[i], anchors[j]
    b, c = [z for z in anchors if z not in (a, d)]
    e, f = [(z - a) / (z - d) for z in (b, c)]
    K = NumberField((x * x - e - f) ** 2 - 4 * e * f, "t")
    r = (K.gen() + (e - f) / K.gen()) / 2
    s = K.gen() - r
    assert r * r == e and s * s == f
    u = PolynomialRing(K, "u").gen()
    G, H = u - a, u - d
    D = (1 - r) * (1 - s) * (a - d)
    A = -2 * D * (H * r * s - G)
    B = D**2 * (e * H - G) * (f * H - G)
    C = A**2 - 4 * B
    assert B == D**2 * (e - 1) * (f - 1) * (u - b) * (u - c)
    assert C == 4 * D**2 * (r - s) ** 2 * (u - a) * (u - d)
    assert all(A(t) for t in anchors)
    disc, c4 = 16 * B**2 * C, 16 * (A**2 - 3 * B)
    assert disc.degree() == 6 and all(c4(t) for t in anchors)
    assert all((1 + a * z) / (1 + d * z) not in (0, e, f) for z in shift)
    # The four finite discriminant zeros are not branch values.
    print(
        "pair",
        i,
        j,
        "orders at a,d,b,c",
        1,
        1,
        2,
        2,
        "degree",
        disc.degree(),
        "nonzero c4 at all four",
    )

# Arithmetic in Shioda's formula, given the geometric intersection counts.
chi = QQ(32) * (1 + 1 + 2 + 2) / 12
corr = QQ(32) / 2
h0, h1 = 2 * chi - corr, 2 * chi + 2 * 8 - corr
pairing = chi + 8 + 8 - 2 * 8 - corr
gram = matrix(QQ, [[h0, 0, 0], [0, h1, pairing], [0, pairing, h1]])
change = matrix(QQ, [[1, 0, 0], [0, 1, 0], [0, QQ(1) / 2, -QQ(1) / 2]])
basis = change * gram * change.transpose()
assert list(gram.diagonal()) == [16, 32, 32] and pairing == 0
assert (2 * gram).det() == 2**17 and basis.det() == 2**12
print("chi", chi, "correction", corr, "doubled determinant", (2 * gram).det())
print("Gram matrix on Q0,Q+,R")
print(basis)

orthogonal = matrix(QQ, [[1, 0, 0], [0, 0, 1], [0, 1, -1]])
assert abs(orthogonal.det()) == 1
final = orthogonal * basis * orthogonal.transpose()
assert final == 16 * matrix.identity(QQ, 3)
print("Gram matrix on Q0,R,Q+-R")
print(final)
