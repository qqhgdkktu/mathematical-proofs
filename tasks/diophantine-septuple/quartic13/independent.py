"""Independent four-embedding check. No imports from the modular verifier."""

from sage.all import EllipticCurve, QQ, GF, Qq, ZZ, PolynomialRing, NumberField, matrix
from itertools import combinations, product
from functools import lru_cache
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertion checks.")

A = EllipticCurve(QQ, [0, 601, 0, -4469256, 2857971600])
P = A(0, 53460)
S = A(1296, 15876)
for p in (83, 103, 1091):
    E = A.change_ring(GF(p))
    print(p, E(P).order(), E(S).order())
    if p == 1091:
        print(E((1 + 34860) * E(P)))
        for h in range(1, 24, 2):
            print(
                h,
                [
                    (
                        1485**2 + ((1 + 34860) * E(P))[0] * (h * E(P) + i * E(S))[0]
                    ).is_square()
                    for i in range(3)
                ],
            )
anchors = [QQ(-55) / 36, QQ(-27) / 20, QQ(5) / 9, QQ(0)]
Bq = {p: Qq(ZZ(p * p), 12, names="j") for p in (103, 83)}
R = PolynomialRing(QQ, "x")
x = R.gen()


@lru_cache(None)
def prepare(i, j):
    a, d = anchors[i], anchors[j]
    e, f = [(u - a) / (u - d) for u in anchors if u not in (a, d)]
    K = NumberField((x * x - e - f) ** 2 - 4 * e * f, "t")
    t = K.gen()
    r = (t + (e - f) / t) / 2
    s = t - r
    assert r * r == e and s * s == f and not K((1 - e) * (1 - f)).is_square()
    return a, d, e, f, K, r, s


@lru_cache(None)
def outer(h):
    return [(h * P + i * S)[0] / 1485 for i in range(3)] + [QQ(0)]


@lru_cache(None)
def marker(i, j, u):
    a, d, e, f, K, r, s = prepare(i, j)
    v2 = (1 + a * u) / (1 + d * u)
    assert v2.is_square()
    w = QQ(v2.sqrt())
    possible = []
    for v in [w, -w]:
        W = (v - r) * (v - s) / ((1 - r) * (1 - s))
        if W.is_square():
            t = W.sqrt()
            assert t * t == W
            possible.append((v, t))
    assert len(possible) == 1
    return possible[0]


@lru_cache(None)
def order_curve(A, B, x, y):
    K = A.parent()
    E = EllipticCurve(K, [0, A, 0, B, 0])
    return E(x, y).order()


def logs(i, j, h, k, p):
    U = outer(h)
    a, d, e, f, K, r0, s0 = prepare(i, j)
    g = (U[k] - a) / (U[k] - d)
    marks = []
    for index in [3] + [m for m in range(3) if m != k]:
        u = U[index]
        v, t = marker(i, j, u)
        vv = (v * v - g) / (1 - g)
        assert vv.is_square()
        Z = t * QQ(vv.sqrt())
        marks.append((v, Z))
    B = Bq[p]
    rng = [
        (sr * B(e).sqrt(), ss * B(f).sqrt()) for sr, ss in product([1, -1], repeat=2)
    ]
    V = []
    residual = []
    orders = []
    for r, s in rng:
        row = []
        res = []
        ords = []
        D = (1 - r) * (1 - s) * (1 - g)
        a2 = -2 * D * (r * s - g)
        a4 = D * D * (e - g) * (f - g)
        E = EllipticCurve(B, [0, a2, 0, a4, 0])
        assert E.discriminant().valuation() == 0
        for v, Z in marks:
            y = sum(c * (r + s) ** j for j, c in enumerate(Z.list()))
            assert (y * y - (v - r) * (v - s) * (v * v - g) / D).valuation() >= 8
            res.append(y.residue())
            X = D * (e - g) * (v - s) / (v - r)
            Y = D * D * (e - g) * (r - s) * y / (v - r) ** 2
            assert X.valuation() == Y.valuation() == 0
            n = order_curve(a2.residue(), a4.residue(), X.residue(), Y.residue())
            assert n % p
            ords.append(n)
            Q = n * E(X, Y)
            t = -Q[0] / Q[1]
            assert t.valuation() >= 1
            row.append((-2 * D * t / (n * p)).residue())
        row.extend(
            [B(1).residue(), (-(1 / (1 - r) + 1 / (1 - s) + 2 / (1 - g)) / 4).residue()]
        )
        V.append(row)
        residual.append(res)
        orders.append(ords)
    mat = matrix(V)
    res = matrix(residual)
    assert mat.nrows() == 4 and mat.ncols() == 5
    return mat, res, orders, [GF(p)(v) for v, z in marks]


def norm_res(matr, R, S):
    ans = matr.__copy__()
    for j in range(3):
        if R.column(j) != S.column(j):
            assert R.column(j) == -S.column(j)
            ans.set_column(j, -ans.column(j))
    return ans


reference = (Path(__file__).parent / "results" / "p103.log").read_text()
for i, j in combinations(range(4), 2):
    A0, R0, orders0, vs = logs(i, j, 13, 0, 83)
    assert A0.matrix_from_columns([0, 1, 2, 3]).det() != 0
    print(
        "83",
        i,
        j,
        "v",
        vs,
        "nonzero",
        flush=True,
    )
    for k in (1, 2):
        for b in (1, 5):
            M, R0, orders, v = logs(i, j, b, k, 103)
            N, R1, _, v1 = logs(i, j, b + 8, k, 103)
            NN, R2, _, v2 = logs(i, j, b + 16, k, 103)
            Prev, Rbase, _, vbase = logs(i, j, b - 8, k, 103)
            assert vbase == v == v1 == v2
            N = norm_res(N, R0, R1)
            NN = norm_res(NN, R0, R2)
            assert NN == 2 * N - M
            assert norm_res(Prev, R0, Rbase) == 2 * M - N
            assert M.column(3) == N.column(3) and M.column(4) == N.column(4)
            if b == 1:
                assert v[1] == v[0] == 1
                assert (R0.column(1) - R0.column(0)).is_zero()
            cols = [0, 2, 3, 4] if b == 1 else [0, 1, 2, 3]
            zeros = []
            for n in range(103):
                mat = M + n * (N - M)
                if b == 1:
                    assert mat.matrix_from_columns([0, 1, 2, 3]).det() == 0
                if mat.matrix_from_columns(cols).det() == 0:
                    zeros.append(n)
            line = f"pair {i} {j} k {k} b {b} zeros {zeros} det(1) "
            assert line in reference
            print("103", i, j, k, b, "v", v, "zeros", zeros, flush=True)
