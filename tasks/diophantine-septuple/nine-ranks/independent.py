"""Recompute the separation tests from the cubic models with SageMath."""

from sage.all import EllipticCurve, GF, QQ, Qp, ZZ
from sage.version import version

if not __debug__:
    raise RuntimeError("Enable assertion checks")

base = EllipticCurve(QQ, [0, 601, 0, -4469256, 2857971600])
P, S = base(0, 53460), base(1296, 15876)
assert P.has_infinite_order() and S.order() == 3
a, d, b, c = map(QQ, ["-55/36", "-27/20", "5/9", "0"])
e, f = [(x - a) / (x - d) for x in (b, c)]
print("SageMath", version)


def models(u, z):
    # Removing D amounts to a quadratic twist. The j-invariant is unchanged.
    F = u.parent()
    G, H = u - F(a), u - F(d)
    B = (F(e) * H - G) * (F(f) * H - G)
    return [EllipticCurve([0, -2 * (H * t - G), 0, B, 0]) for t in (z, -z)]


K = Qp(103, prec=18)
A = base.base_extend(K)(P)
z = K(e * f).sqrt()
if (z - 514).valuation() < 2:
    z = -z
assert (z - 514).valuation() >= 2
survivors = []
for n in range(1, 104):
    u = ((1 + 4 * n) * A)[0] / 1485
    j1, j2 = [E.j_invariant() for E in models(u, -z)]
    assert j1.valuation() == j2.valuation() <= -2
    v = (j1 / j2) ** 102
    assert (
        v.precision_absolute() >= 2 and (v - 1 - 103 * (57 + 41 * n)).valuation() >= 2
    )
    if (v - 1).valuation() >= 2:
        survivors.append(1 + 4 * n)
assert survivors == [317]
print("103-adic evaluation on 103 actual multiples:", survivors)

for p, order, k, indices in [(61, 8, 1, [1, 3, 5, 7]), (8573, 206, 0, [317])]:
    K = GF(p)
    E = base.change_ring(K)
    assert E(P).order() == order
    for h in indices:
        u = (h * E(P) + k * E(S))[0] / 1485
        pair = models(u, K(e * f).sqrt())
        tr = [ZZ(C.trace_of_frobenius()) for C in pair]
        assert all(t % p for t in tr)
        fields = [(t * t - 4 * p).squarefree_part() for t in tr]
        assert fields[0] != fields[1]
        print(
            "prime",
            p,
            "index",
            h,
            "absolute traces",
            sorted(map(abs, tr)),
            "field classes",
            sorted(fields),
        )
