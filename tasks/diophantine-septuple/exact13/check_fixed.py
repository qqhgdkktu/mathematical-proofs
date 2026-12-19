"""Finite checks for the two residue disks of V_13 on B_{01,2}(13).

Run with SageMath's Python 3, with its bin directory on PATH. The script
takes no input and does not import any verifier or stored calculation.
All elliptic logarithm residues are computed in Z/(103^2), not by rounding.

This checks the numerical ingredients of the rank implication. The proof
uses the split cubic Kummer map, pullback in Pic^0 and the elliptic
logarithm, as explained in the accompanying text. No rank upper bound is
computed here.
"""

from itertools import combinations, product
from math import prod

from sage.all import (
    EllipticCurve,
    GF,
    Integers,
    NumberField,
    PolynomialRing,
    QQ,
    ZZ,
    matrix,
)


if not __debug__:
    raise RuntimeError("Run without -O so that all checks are enabled.")


p = 103
F = GF(p)
L = Integers(p**2)
roots = (-2673, 972, 1100)
E = EllipticCurve(
    QQ, [0, -sum(roots), 0, sum(a * b for a, b in combinations(roots, 2)), -prod(roots)]
)
P = E(0, 53460)
S = E(1296, 15876)
a, d, b = QQ(-55) / 36, QQ(-27) / 20, QQ(5) / 9
anchors = [a, d, b]
u = [(13 * P + j * S)[0] / 1485 for j in range(3)]
V = anchors + u


def squareclass(coords):
    return tuple(QQ(t).squarefree_part() for t in coords)


def check_anchors():
    """Check all six entries, the branch exclusions, and E(Q)/2E(Q)."""
    assert len(set(V)) == 6 and 0 not in V
    assert all(not (1 + t * t).is_square() for t in V)
    assert all((1 + x * y).is_square() for x, y in combinations(V, 2))
    assert all(not (1 - x / y).is_square() for x in V for y in V if x != y)
    assert sorted(-1485 / t for t in anchors) == list(roots)
    assert P[1] ** 2 == prod(-r for r in roots)
    assert 3 * S == E(0)
    print(
        "V13: 15 square tests, 6 diagonal nonsquares, 30 ordered zero-radicand exclusions"
    )

    e1, e2, e3 = roots
    assert (e2 - e1, e3 - e1, e3 - e2) == (3**6 * 5, 7**3 * 11, 2**7)
    candidates = {
        (f * g, s * f, s * g)
        for f, g, s in product((1, 3, 5, 15), (1, 7, 11, 77), (-2, -1, 1, 2))
    }
    counts = [len(candidates)]
    for q, modulus in ((2, 16), (3, 9), (5, 25)):
        # X=n/c^2 in lowest terms, checked at this prime only.
        residues = {
            tuple((n - r * c * c) % modulus for r in roots)
            for n, c in product(range(modulus), repeat=2)
            if n % q or c % q
        }
        squares = {i * i % modulus for i in range(modulus)}

        def possible(triple):
            sets = [{d * x % modulus for x in squares} for d in triple]
            return any(all(x in T for x, T in zip(row, sets)) for row in residues)

        candidates = {c for c in candidates if possible(c)}
        counts.append(len(candidates))
    assert counts == [64, 24, 12, 8]

    # The exceptional Kummer coordinate at a root r is the product
    # of the other two differences. The identity has trivial image.
    torsion = {(1, 1, 1)}
    for r in roots:
        t = prod(r - s for s in roots if s != r)
        torsion.add(squareclass([t if r == s else r - s for s in roots]))
    image_P = squareclass([-r for r in roots])
    shifted = {squareclass([x * y for x, y in zip(image_P, row)]) for row in torsion}
    assert len(torsion) == 4 and torsion.isdisjoint(shifted)
    assert torsion | shifted == candidates
    print("Kummer counts:", counts)
    print("E[2] images:", sorted(torsion), "P:", image_P)


def order_by_counting(curve):
    """Count points of a short or general monic cubic y^2=x^3+A*x^2+B*x+C."""
    a1, A, a3, B, C = curve.a_invariants()
    assert a1 == a3 == 0 and curve.discriminant() != 0
    n = 1
    for x in F:
        rhs = x**3 + A * x * x + B * x + C
        n += 1 if rhs == 0 else (2 if rhs.is_square() else 0)
    return n


def check_disks():
    """Five iterations leave 32W of order dividing three modulo 103."""
    E0 = E.change_ring(F)
    p0, s0 = E0(P), E0(S)
    assert order_by_counting(E0) == 96
    assert 4 * p0 == E0(0) and 2 * p0 != E0(0)
    assert 3 * s0 == E0(0) and s0 != E0(0)
    assert len(set(map(F, roots))) == 3
    assert {32 * W for W in E0} == {j * s0 for j in range(3)}
    assert all((j * p0 - (3 * p0 if j % 2 else E0(0))) * 2 == E0(0) for j in range(4))

    X = [p0 + j * s0 for j in range(3)]
    assert all(Q[2] == 1 for Q in X)
    assert [int(Q[0]) for Q in X] == [0, 77, 64]
    assert [Q[0] for Q in X] == [1485 * F(x) for x in u]
    rad = [1485**2 + Q[0] ** 2 for Q in X]
    assert list(map(int, rad)) == [98, 53, 74]
    assert [t.is_square() for t in rad] == [True, False, False]
    print("At 103: #E=96, ord(P)=4, ord(S)=3, outer X=[0, 77, 64]")
    print("Scaled diagonal tests:", rad, "only j=0 survives")


def embedding(r0, s0):
    """The unique lifts of the two indicated square roots to Z/(103^2)."""

    def lift(x, residue):
        y = L(residue)
        z = y - (y * y - L(x)) / (2 * y)
        assert z * z == L(x) and F(z) == F(residue)
        return z

    rho, sigma = lift(e, r0), lift(f, s0)
    w0 = (49 * rho + 27 * sigma) / 5
    assert (w0**2 - 138) ** 2 == 4 * 105 * 33

    def evaluate(x):
        coeffs = K(x).list()
        assert all(t.denominator() % p for t in coeffs)
        return sum((L(t) * w0**i for i, t in enumerate(coeffs)), L(0))

    assert evaluate(r) == rho and evaluate(s) == sigma
    return evaluate


def check_map():
    """A polynomial identity after clearing (v-r)^4, and the differential."""
    t = PolynomialRing(K, "v").gen()
    xnum, xden = H * (t - s), t - r
    quartic = (t - r) * (t - s) * (t * t - g) / D
    assert J**2 * quartic == xnum * xden * (xnum**2 + A * xnum * xden + B * xden**2)
    assert -D * H * (s - r) == J
    assert A**2 - 4 * B == 4 * D**2 * g * (r - s) ** 2
    assert curve.discriminant() != 0


def mark(x, first_residue):
    """Choose one global sign by the first embedding, never four local signs."""

    def W(v):
        return (v - r) * (v - s) / ((1 - r) * (1 - s))

    t = (1 + a * x) / (1 + d * x)
    assert t.is_square() and t != 0
    v0 = QQ(t.sqrt())
    choices = [v for v in (v0, -v0) if W(v).is_square()]
    assert len(choices) == 1
    v = choices[0]
    h2 = (1 + u[2] * x) / (1 + d * x)
    assert h2 == (v * v - g) / (1 - g) and h2.is_square() and h2 != 0
    z = W(v).sqrt() * QQ(h2.sqrt())
    if F(places[0](z)) != first_residue:
        z = -z
    assert F(places[0](z)) == first_residue
    assert z * z == (v - r) * (v - s) * (v * v - g) / D
    Q = curve(H * (v - s) / (v - r), J * z / (v - r) ** 2)
    return v, z, Q


def check_logs():
    marks = [mark(x, residue) for x, residue in zip((QQ(0), u[0], u[1]), (1, -1, 30))]
    assert marks[0][:2] == (1, 1)
    assert [F(v) for v, z, Q in marks] == [1, 1, 66]
    assert [F(x) for x in u] == [0, 100, 47]
    assert [F(x) for x in (e, f, g)] == [8, 13, 40]
    print(
        "u mod 103:", [F(x) for x in u], "v at the marks:", [F(v) for v, z, Q in marks]
    )
    print("Embeddings (r,s):", residues)
    sizes, logs, zvals, params = [], [], [], []
    for j in places:
        assert j(D).is_unit() and j(r - s).is_unit()
        assert all(j(v - r).is_unit() and j(z).is_unit() for v, z, Q in marks)
        C = EllipticCurve(L, [0, j(A), 0, j(B), 0])
        assert C.discriminant().is_unit()
        n = order_by_counting(C.change_ring(F))
        assert n % p
        sizes.append(n)
        row, zz, tau = [], [], []
        for v, z, Q in marks:
            R = C(j(Q[0]), j(Q[1]))
            T = n * R
            assert T[1].is_unit() and F(T[0]) == F(T[2]) == 0
            t = -T[0] / T[1]
            # The formal logarithm is t modulo p^2 on the kernel of reduction.
            # The scaling of dX/(2y) to dv/Z is -2D. Divide by n before p.
            value = ZZ(-2 * j(D) * t / n)
            assert value % p == 0
            row.append(F(value // p))
            zz.append(F(j(z)))
            tau.append(F(ZZ(t) // p))
        logs.append(row)
        zvals.append(zz)
        params.append(tau)

    M = matrix(F, logs).transpose()
    Z = matrix(F, zvals).transpose()
    assert sizes == [94, 110, 98, 114]
    assert Z == matrix(F, [[1, 1, 1, 1], [-1, 1, 1, -1], [30, 7, 81, 91]])
    assert M == matrix(F, [[16, 20, 67, 30], [57, 50, 97, 43], [61, 43, 98, 1]])
    print("Reduction orders #B:", sizes)
    print("Z rows (0, u0, u1):")
    print(Z)
    print("Formal parameter rows tau([#B]Q)/103 mod 103:")
    print(matrix(F, params).transpose())
    print("Logarithm rows Lambda(Q)/103 mod 103:")
    print(M)
    for i, expected in enumerate((63, 14)):
        direction = matrix(F, [[1 / z for z in Z.row(i)]])
        determinant = M.stack(direction).det()
        assert determinant == expected
        print("Center", ("0", "u0")[i], "direction", direction, "det", determinant)


if __name__ == "__main__":
    check_anchors()
    check_disks()
    t = PolynomialRing(QQ, "t").gen()
    K = NumberField((t * t - 138) ** 2 - 4 * 105 * 33, "w")
    w = K.gen()
    alpha = (w + 72 / w) / 2
    beta = w - alpha
    assert K.degree() == 4 and alpha**2 == 105 and beta**2 == 33
    r, s = 5 * alpha / 49, 5 * beta / 27
    e, f, g = [(x - a) / (x - d) for x in (b, QQ(0), u[2])]
    assert r * r == e and s * s == f
    assert not K((1 - e) * (1 - f)).is_square()
    D = (1 - r) * (1 - s) * (1 - g)
    A, B = -2 * D * (r * s - g), D**2 * (e - g) * (f - g)
    H, J = D * (e - g), D**2 * (e - g) * (r - s)
    curve = EllipticCurve(K, [0, A, 0, B, 0])
    residues = list(product((76, 27), (61, 42)))
    places = [embedding(*pair) for pair in residues]
    check_map()
    check_logs()
