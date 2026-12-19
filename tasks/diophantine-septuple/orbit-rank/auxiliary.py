"""Check the ordinary logarithm tests at the auxiliary primes.

Run with SageMath's Python. The input exceptions at 103 and the congruence
m = 1 (mod 2472) have separate proofs. Each CSV row is checked on its own
curve, including the rows for complementary pairs.
"""

import csv
from functools import lru_cache
from itertools import product
from math import lcm
from pathlib import Path

from auxiliary_data import expected as EXCEPTIONS
from sage.all import EllipticCurve, GF, PolynomialRing, QQ, Qp, Qq, ZZ, matrix

if not __debug__:
    raise RuntimeError("Enable assertion checks.")

T = (QQ(-55) / 36, QQ(-27) / 20, QQ(5) / 9, QQ(0))
ROOTS = (972, 1100, -2673, None)


@lru_cache(None)
def setup(p):
    assert ZZ(p).is_prime(proof=True)
    F = Qp(p, 16)
    L = Qq(ZZ(p * p), 16, names="j")
    E = EllipticCurve(F, [0, 601, 0, -4469256, 2857971600])
    assert E.discriminant().valuation() == 0
    P, S = E(0, 53460), E(1296, 15876)
    order = int(E.change_ring(GF(p))(0, 53460).order())
    assert 2472 % (2 * order) == 0
    return F, L, P, S, lcm(4, 2 * order)


def unit(x):
    assert x.valuation() == 0 and x.precision_absolute() >= 4
    return x


def root(x):
    # A single rational p-adic root for all four embeddings.
    y = unit(x).sqrt()
    return -y if int(y.residue()) > y.parent().prime() // 2 else y


@lru_cache(None)
def orbit(p, h):
    F, _, P, S, _ = setup(p)
    out = []
    for ell in range(3):
        R = ((h - 1) // 2) * P + 2 * ell * S
        Q = P + R
        u = unit((Q + R)[0] / 1485)

        def chord(A, x):
            m = (A[1] - R[1]) / unit(A[0] - R[0])
            return unit(A[1] + m * (x - A[0]))

        values = [chord(Q, x) / chord(P, x) for x in ROOTS[:3]] + [F(1)]
        for y, t in zip(values, T):
            assert (unit(y) ** 2 - (1 + t * u)).valuation() >= 4
        out.append((u, values))
    return out + [(F(0), [F(1)] * 4)]


@lru_cache(None)
def cardinality(a, b):
    return int(EllipticCurve(a.parent(), [0, a, 0, b, 0]).cardinality())


def rows(p, h, i, j, k, N):
    F, L, _, _, _ = setup(p)
    U = orbit(p, h)
    a, d = T[i], T[j]
    m, n = [z for z in range(4) if z not in (i, j)]
    e, f = [(T[z] - a) / (T[z] - d) for z in (m, n)]
    g = unit(U[k][0] - a) / unit(U[k][0] - d)
    for x in (e, f, e - f, 1 - e, 1 - f, 1 - g, e - g, f - g):
        unit(F(x))

    marks = []
    for ell in [3] + [z for z in range(3) if z != k]:
        u, y = U[ell]
        v, wb, wc = [y[z] / y[j] for z in (i, m, n)]
        ce, cf = (v - e) / (1 - e) + wb, (v - f) / (1 - f) + wc
        be, bf = (v - 1) / (1 - e), (v - 1) / (1 - f)
        t = root(unit(1 + U[k][0] * u) / unit(1 + d * u))
        marks.append((v, ce, cf, be, bf, t / (2 * root(ce * cf))))

    logs, signs, orders = [], [], []
    for sr, ss in product((1, -1), repeat=2):
        r, s = sr * L(e).sqrt(), ss * L(f).sqrt()
        D = unit((1 - r) * (1 - s) * (1 - g))
        A, B = -2 * D * (r * s - g), D**2 * (e - g) * (f - g)
        E = EllipticCurve(L, [0, A, 0, B, 0])
        unit(E.discriminant())
        orders.append(cardinality(A.residue(), B.residue()))
        row, zz = [], []
        for v, ce, cf, be, bf, scale in marks:
            Z = unit((ce + be * r) * (cf + bf * s) * scale)
            assert (Z**2 - (v - r) * (v - s) * (v**2 - g) / D).valuation() >= 4
            zz.append(Z.residue())
            X = unit(D * (e - g) * unit(v - s) / unit(v - r))
            Y = unit(D**2 * (e - g) * (r - s) * Z / (v - r) ** 2)
            Q = N * E(X, Y)
            tau = -Q[0] / Q[1]
            assert tau.valuation() >= 1 and tau.precision_absolute() >= 3
            row.append((-2 * D * tau / (N * p)).residue())
        assert zz[0] == 1
        logs.append(row + [L(1).residue()])
        signs.append(zz)
    assert lcm(*orders) == N
    return matrix(logs), matrix(signs)


def verify(p, h, i, j, k, M, N, c2, c1, c0):
    assert 0 < h < 2472 and h % 4 == 1 and i < j and 0 <= k < 3
    assert M == setup(p)[4] and N > 0 and N % p
    V, signs = rows(p, h, i, j, k, N)
    W, signs1 = rows(p, h + M, i, j, k, N)
    X, signs2 = rows(p, h + 2 * M, i, j, k, N)
    assert signs == signs1 == signs2 and X == 2 * W - V
    R = PolynomialRing(V.base_ring(), "z")
    z = R.gen()
    f = (V.change_ring(R) + z * (W - V).change_ring(R)).det()
    assert f.degree() == 3 and all(0 <= c < p for c in (c2, c1, c0))
    assert f.monic() == z**3 + c2 * z**2 + c1 * z + c0
    assert (pow(z, p, f) - z).gcd(f).degree() == 0
    print(f"{i}{j} k={k} h={h}+{M}z p={p}  {f.monic()}", flush=True)


def main():
    expected = {
        (ij, k, H + 824 * u)
        for ij, lists in EXCEPTIONS.items()
        for k, values in enumerate(lists)
        for H in values
        for u in range(3)
    }
    covered = set()
    with Path(__file__).with_name("exceptions.csv").open() as stream:
        table = csv.reader(stream)
        assert next(table) == "p h i j k period annihilator c2 c1 c0".split()
        cases = [tuple(map(int, row)) for row in table]
    for case in cases:
        p, h, i, j, k, M = case[:6]
        verify(*case)
        step = lcm(M, 824)
        assert 2472 % step == 0 and h < step
        for H in range(h, 2472, step):
            key = (f"{i}{j}", k, H)
            assert key not in covered and key in expected
            covered.add(key)
    assert expected == covered
    print(
        f"{len(cases)} root-free cubics, {len(covered)} exceptional classes modulo 2472"
    )


if __name__ == "__main__":
    main()
