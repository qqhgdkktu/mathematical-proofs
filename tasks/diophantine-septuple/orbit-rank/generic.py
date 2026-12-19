"""Upper bounds over K(E0) by two-isogeny descent and evaluations.

The supplied functions are test vectors. They need not be a basis.
Input polynomials A(X),B(X) have ascending coefficients, in the power
basis of w = sqrt(m) + sqrt(n), and stand for A(X)+Y B(X).
"""

from pathlib import Path
import json
from itertools import product
from sage.all import (
    QQ,
    GF,
    ZZ,
    EllipticCurve,
    NumberField,
    polygen,
    prod,
    matrix,
    vector,
)

if not __debug__:
    raise RuntimeError("Enable assertion checks.")

ROOTS = (-2673, 972, 1100)
T = (-QQ(55) / 36, -QQ(27) / 20, QQ(5) / 9, QQ(0))
FIELDS = {1: (105, 33), 2: (-14, -11), 3: (-6, 15)}
PROBES = {
    "01": [97, 103, 131, 157],
    "23": [97, 101, 107, 131, 157],
    "02": [23, 59, 157],
    "13": [113, 137, 157, 397, 449],
    "03": [127, 131, 179, 491, 557, 659],
    "12": [59, 103, 127],
}
KERNEL = {"01": 2, "23": 3, "02": 2, "13": 3, "03": 2, "12": 3}
A0 = [0, 601, 0, -4469256, 2857971600]
E0 = EllipticCurve(QQ, A0)
P = E0(0, 53460)
# H_i, with P+2H_i above the i-th anchor, i=0,1,2.
HALVES = [
    (4321, 9486, 126, 1191330, 18270, QQ(8085) / 8, (165, 30, 22)),
    (1129, 114, 30, -42450, 1158, QQ(18711) / 8, (21, -6, -14)),
    (106, 576, 36, 20340, -2340, 1155, (105, 15, 7)),
]


def square_in(q, chars):
    return any(
        QQ(q / d).is_square()
        for d in [QQ(prod(L)) for L in product(*[(1, s) for s in chars])]
    )


def delta(Q):
    if not Q:
        return (QQ(1),) * 3
    x = Q[0]
    return tuple(
        x - y if x != y else prod(x - z for z in ROOTS if y != z) for y in ROOTS
    )


def arithmetic(j):
    chars = FIELDS[j]
    v = polygen(QQ, "x")
    L = NumberField((v**2 - sum(chars)) ** 2 - 4 * prod(chars), "w")
    params = [(z - T[0]) / (z - T[j]) for z in T if z not in (T[0], T[j])]
    assert all(square_in(z, chars) for z in params)
    assert all(not z.is_square() for z in [*params, prod(params)])
    tors = [E0(0)] + [E0(z, 0) for z in ROOTS]
    # Ranks of the Kummer images of E[2] and -P+E[2] after extending constants.
    for Q in tors[1:] + [U - P for U in tors]:
        assert not all(square_in(q, chars) for q in delta(Q))
    for group in [tors[1:], [U - P for U in tors]]:
        sizes = []
        for Q in group:
            assert prod(delta(Q)).is_square()
            nz = sum(not square_in(v, chars) for v in delta(Q))
            assert nz in [2, 3]
            sizes.append(2 ** (nz - 1))
        print("  half-orbit degrees", sizes)
        assert sorted(sizes) == ([2, 4, 4] if len(group) == 3 else [2, 2, 4, 4])
    for i, (D, x0, x1, y0, y1, c, classes) in enumerate(HALVES):
        assert not square_in(D, chars)
        M = NumberField(v * v - D, "t")
        z = M.gen()
        E = E0.base_extend(M)
        H = E(x0 + x1 * z, y0 + y1 * z)
        assert E(P) + 2 * H == E(1485 * T[i], c * z)
        for U in tors:
            for a, d in zip(delta(H + E(U)), classes):
                assert QQ(a.norm() / d).is_square() and not QQ(d).is_square()
        if i not in (0, j) and j != 3:
            continue
        if j == 3 and i == 0:
            continue
        retained = [s for s, q in enumerate(classes) if square_in(q, chars)]
        if j == 3:
            assert retained == [1]
            assert ((delta(H + E(tors[3]))[1] / delta(H)[1]) / 2).is_square()
            assert not square_in(2, (*chars, D))
        else:
            assert not retained
    pair = (0, j) if j < 3 else (1, 2)
    assert not square_in(prod(HALVES[i][0] for i in pair), chars)
    print("  constant intersection trivial, parity constraints independent")
    return L


def functions(L, pair_id, j):
    raw = json.loads((Path(__file__).parent / f"data/test{j}.json").read_text())
    x = polygen(L, "X")

    def unpack(coeffs):
        assert all(len(entry) == 4 for entry in coeffs)
        return x.parent()([L(list(map(QQ, a))) for a in coeffs])

    return [(unpack(a), unpack(b)) for a, b in raw[pair_id]]


def support(L, pair_id, tests):
    x = tests[0][0].parent().gen()
    F = prod(x - e for e in ROOTS)

    def twice(v):
        return F.derivative()(v) ** 2 / (4 * F(v)) - 601 - 2 * v

    r = twice(twice(x))
    targets = [1485 * T[int(i)] for i in pair_id]

    def red(v, q):
        return v.numerator() * v.denominator().inverse_mod(q) % q

    for A, B in tests:
        assert A or B
        if not B:
            # Zeros at branch abscissae are even. Other zeros lie over [4]U=O.
            for q, n in A.factor():
                if n % 2 and F % q:
                    assert 0 in targets and not r.denominator() % q
            continue
        assert A.gcd(B).degree() == 0
        if max(2 * A.degree(), 3 + 2 * B.degree()) % 2:
            assert 0 in targets  # pole at O
        for q, n in (A * A - F * B * B).factor():
            if n % 2 == 0:
                continue
            y = (-A * B.inverse_mod(q)) % q
            assert not (y * y - F) % q
            if not r.denominator() % q:
                assert 0 in targets
                continue
            X = red(r, q)
            Y = red(r.derivative() / 4, q) * y % q
            assert not (Y * Y - F(X)) % q
            slope = (Y - 53460) * X.inverse_mod(q) % q
            assert any(not (slope**2 - 601 - X - t) % q for t in targets)


def evaluations(L, pair_id, tests):
    rows = []
    for p in PROBES[pair_id]:
        assert ZZ(p).is_prime(proof=True) and p > 11
        field = GF(p)
        factors = L.polynomial().change_ring(field).roots(multiplicities=False)
        assert len(factors) == 4
        E = EllipticCurve(field, A0)
        targets = [field(1485 * T[i]) for i in range(4) if str(i) not in pair_id]
        assert len(set(map(field, T))) == 4
        points = []
        for Q in E.points():
            Z = E(0, 53460) + 4 * Q
            if Q and Z and Z[0] in targets and Z[1]:
                points.append(Q.xy())
        for z in factors:

            def at_prime(f):
                return field["X"](
                    [v.polynomial().change_ring(field)(z) for v in f.list()]
                )

            polys = [(at_prime(A), at_prime(B)) for A, B in tests]
            vectors = []
            for x, y in points:
                values = [A(x) + y * B(x) for A, B in polys]
                if all(values):
                    vectors.append(
                        vector(GF(2), [int(not q.is_square()) for q in values])
                    )
            rows.extend(v + vectors[0] for v in vectors[1:])
    mat = matrix(GF(2), rows)
    assert mat.ncols() == (16 if "3" in pair_id else 10)
    piv = mat.pivot_rows()
    assert mat.rank() == len(piv) == mat.ncols() - KERNEL[pair_id]
    print(
        " ",
        pair_id,
        "tests",
        len(tests),
        "comparisons",
        len(rows),
        "rank",
        mat.rank(),
        "bound",
        KERNEL[pair_id],
    )
    return KERNEL[pair_id]


def main():
    for j in (1, 2, 3):
        print("field", FIELDS[j], flush=True)
        L = arithmetic(j)
        total = 0
        for pair_id in ["0" + str(j), "".join(str(i) for i in (1, 2, 3) if i != j)]:
            tests = functions(L, pair_id, j)
            support(L, pair_id, tests)
            total += evaluations(L, pair_id, tests)
        assert total - 2 == 3
        print("  generic rank at most", total - 2, flush=True)


if __name__ == "__main__":
    main()
