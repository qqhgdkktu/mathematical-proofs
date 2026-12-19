"""Check normalized roots and exceptional leading coefficients directly on E."""

from sage.all import QQ, EllipticCurve, prod
from itertools import permutations
from collections import Counter

cases = Counter()
for params in [(3, 8, 15), (-1, 3, 8), (1, 4, 9), (-1, -4, -9), (1, -3, -8)]:
    A = tuple(map(QQ, params))
    m = prod(A)
    roots = [-m / i for i in A]
    a2 = -sum(roots)
    a4 = sum(roots[i - 1] * roots[i] for i in range(3))
    E = EllipticCurve(QQ, [0, a2, 0, a4, m * m])
    P = E(0, m)
    identity = E(0)
    TG = [E(x, 0) for x in roots]
    seq = {P, -P, identity, *TG}
    for t in (1, -1):
        if all((1 + i * t).is_square() for i in A):
            q = E(m * t, m * prod((1 + i * t).sqrt() for i in A))
            seq.update((q, -q))
    seen = set()
    for q in seq:
        seen.update((q - P).division_points(2))
    seen.update([k * P + T for k in range(-2, 4) for T in [identity, *TG]])
    F = E.formal_group()
    x0, y0 = F.x(45), F.y(45)
    for R in seen:
        if R:
            x1, y1 = R.xy()
            s = (y1 - y0) / (x1 - x0)
            x = s * s - a2 - x1 - x0
            y = s * (x1 - x) - y1
        else:
            x, y = x0, y0
        mu = (3 * x * x + 2 * a2 * x + a4) / (2 * y)
        x2 = mu * mu - a2 - 2 * x
        y2 = mu * (x - x2) - y
        nu = (y2 - m) / x2
        qx = nu * nu - a2 - x2
        Y = {}
        for i in A:
            e = -m / i
            root2 = (y + mu * (e - x)) / (x - e)
            Yi = (m + nu * e) / (-e * root2)
            assert (Yi * Yi - 1 - i * qx / m).valuation() >= 10
            if R == identity:
                assert Yi[0] == 1
            Y[i] = Yi
        for a, d, b in permutations(A):
            H = (Y[a] + Y[b]) * (Y[d] + Y[b]) * (Y[d] + 1) * (Y[a] + 1)
            G = H / (x + a * d)
            assert G.valuation() % 2 == 0 and G[G.valuation()].is_square()
            eta = P + 2 * R
            kind = (
                "infty"
                if not eta
                else "zero-xi"
                if not eta[0]
                else "zero-root"
                if not eta[1]
                else "nonzero"
            )
            cases[kind] += 1
print(sorted(cases.items()))
