"""Smooth-locus calculation for all eighteen labels at 103.

Scale X and y by H^2 and H^3. Do not exchange the anchors when d=0.
Use h=9,17,25 and h=5,13,21 to avoid the singular generic fibre at h=1.
"""

from functools import lru_cache
from itertools import combinations, product

from sage.all import ZZ, Qp, Qq, EllipticCurve, PolynomialRing, matrix

from auxiliary import T, ROOTS, unit, EXCEPTIONS

if not __debug__:
    raise RuntimeError("Enable assertion checks.")

p = 103
F = Qp(p, 64)
L = Qq(ZZ(p * p), 64, names="w")
E0 = EllipticCurve(F, [0, 601, 0, -4469256, 2857971600])
P, S = E0(0, 53460), E0(1296, 15876)


@lru_cache(None)
def family(h):
    values = []
    for ell in range(3):
        V = ((h - 1) // 2) * P + 2 * ell * S
        Q = P + V
        x = (Q + V)[0] / 1485
        assert x.valuation() >= 0 and x != 0

        def chord(A, t):
            return V[1] + (A[1] - V[1]) / (A[0] - V[0]) * (t - V[0])

        y = [chord(Q, t) / chord(P, t) for t in ROOTS[:3]] + [F(1)]
        for t, w in zip(T, y):
            assert (1 + t * x - unit(w) ** 2).valuation() >= 8
        values.append((x, y))
    return values + [(F(0), [F(1)] * 4)]


@lru_cache(None)
def order(a, b):
    return int(EllipticCurve(a.parent(), [0, a, 0, b, 0]).cardinality())


def run(h, i, j, k):
    U = family(h)
    u = U[k][0]
    a, d = T[i], T[j]
    b, c = [ell for ell in range(4) if ell not in (i, j)]
    e, f = [(T[ell] - a) / (T[ell] - d) for ell in (b, c)]
    H, G = u - d, u - a
    marks = []
    for ell in [3] + [ell for ell in range(3) if ell != k]:
        x, y = U[ell]
        v, wb, wc = [y[ell] / y[j] for ell in (i, b, c)]
        ce = (v - e) / (1 - e) + wb
        cf = (v - f) / (1 - f) + wc
        q = unit((1 + u * x) / (1 + d * x)).sqrt() / (2 * (ce * cf).sqrt())
        marks.append((v, ce, cf, q))
    result, residues = [], []
    for sr, ss in product([1, -1], repeat=2):
        r, s = sr * L(e).sqrt(), ss * L(f).sqrt()
        D = unit((1 - r) * (1 - s) * (H - G))
        A = -2 * D * (r * s * H - G)
        B = D**2 * (e * H - G) * (f * H - G)
        E = EllipticCurve(L, [0, A, 0, B, 0])
        if k == 0:
            assert E.discriminant().valuation() > 0 and E.c4().valuation() == 0
            tangent = A if d else -A / 2
            N = p * p - (1 if tangent.residue().is_square() else -1)
        else:
            unit(E.discriminant())
            N = order(A.residue(), B.residue())
        assert N % p
        row, zz = [], []
        for v, ce, cf, scale in marks:
            Z = unit(
                (ce + (v - 1) * r / (1 - e)) * (cf + (v - 1) * s / (1 - f)) * scale
            )
            assert (Z**2 - (v - r) * (v - s) * (v**2 * H - G) / D).valuation() >= 4
            zz.append(Z.residue())
            X = unit(D * (e * H - G) * unit(v - s) / unit(v - r))
            Y = unit(D**2 * (e * H - G) * (r - s) * Z / (v - r) ** 2)
            Q = N * E(X, Y)
            t = -Q[0] / Q[1]
            assert t.valuation() >= 1 and t.precision_absolute() >= 4
            row.append((-2 * D * t / (N * p)).residue())
        C = -(1 / (1 - r) + 1 / (1 - s) + 2 * H / (H - G)) / 4
        result.append(row + [L(1).residue(), C.residue()])
        residues.append(zz)
    return matrix(result), matrix(residues)


def aligned(h, i, j, k, signs):
    V, Z = run(h, i, j, k)
    for col in range(3):
        if Z.column(col) != signs.column(col):
            assert Z.column(col) == -signs.column(col)
            V.set_column(col, -V.column(col))
    return V


def main():
    count = 0
    for i, j in combinations(range(4), 2):
        for k in range(3):
            bad = []
            for base in [9, 5]:
                V, Z = run(base, i, j, k)
                W = aligned(base + 8, i, j, k, Z)
                X = aligned(base + 16, i, j, k, Z)
                assert X == 2 * W - V
                R = PolynomialRing(V.base_ring(), "n")
                M = V.change_ring(R) + (R.gen() - int(base == 9)) * (W - V).change_ring(
                    R
                )
                if k and base == 9:
                    assert Z.column(1) in (Z.column(0), -Z.column(0))
                    cols = [0, 2, 3, 4]
                else:
                    cols = [0, 1, 2, 3]
                f = M.matrix_from_columns(cols).det()
                assert f != 0
                zeros = [n for n in range(p) if f(n) == 0]
                bad.extend([base % 8 + 8 * n for n in zeros])
                print(f"{i}{j} k={k} h={base % 8}+8n {f.monic()} {zeros}", flush=True)
            assert sorted(bad) == EXCEPTIONS[f"{i}{j}"][k]
            count += len(bad)
    assert count == 46
    print("18 labels, 206 classes per label, 46 singular tests modulo 824")


if __name__ == "__main__":
    main()
