"""Alternative direct halving via norms in K(sqrt(g)), no division polynomial."""

import ast
import itertools
from pathlib import Path
from sage.all import QQ, ZZ, EllipticCurve, NumberField, matrix, GF

if not __debug__:
    raise RuntimeError("Enable assertion checks.")

mapfile = Path(__file__).with_name("results") / "halving.log"
rows = [
    ast.literal_eval(s.split(") ", 1)[1])
    for s in mapfile.read_text().splitlines()
    if s.startswith("witnesses (")
]
assert len(rows) == 6
t = [-QQ(55) / 36, -QQ(27) / 20, QQ(5) / 9, QQ(0)]
fields = [(105, 33), (-14, -11), (-6, 15), (30, -3), (22, 7), (165, 21)]
U = EllipticCurve([0, 601, 0, -4469256, 2857971600])
P = U(0, 53460)
S = U(1296, 15876)


def z(R):
    return R[0] / 1485


assert (z(P + S), z(P - S)) == (-QQ(32) / 45, QQ(13) / 20)
Y = QQ["Y"].gen()
for ix, (i, j) in enumerate(itertools.combinations(range(4), 2)):
    a, d = t[i], t[j]
    b, c = [w for w in t if w not in [a, d]]
    e, f = (b - a) / (b - d), (c - a) / (c - d)
    m, n = fields[ix]
    K = NumberField((Y**2 - m - n) ** 2 - 4 * m * n, "w")
    W = K.gen()
    R0 = (W + (m - n) / W) / 2
    S0 = W - R0
    assert (R0**2, S0**2) == (m, n)
    cm, cn = (e / m).sqrt(), (f / n).sqrt()
    r, s = cm * R0, cn * S0
    assert r * r == e and s * s == f
    D = (1 - r) * (1 - s) * (a - d)
    assert not K((1 - e) * (1 - f)).is_square()

    def pick(xi):
        v = ((1 + a * xi) / (1 + d * xi)).sqrt()
        vs = [
            w for w in [v, -v] if ((w - r) * (w - s) / ((1 - r) * (1 - s))).is_square()
        ]
        assert len(vs) == 1
        return vs[0]

    print("ij", i, j, "V(O)", pick(z(P + S)) * pick(z(P - S)))
    u = z(5 * P)
    G, H = u - a, u - d
    g = G / H
    A = -2 * D * (H * r * s - G)
    B = D**2 * (e * H - G) * (f * H - G)
    E = EllipticCurve(K, [0, A, 0, B, 0])
    T = E(0, 0)
    assert E.discriminant() and not K(g).is_square()

    def point(xi):
        v = pick(xi)
        x = D * (e * H - G) * (v - s) / (v - r)
        return E(x, (x * (x * x + A * x + B)).sqrt())

    P0, Pp, Pm = point(QQ(0)), point(z(5 * P + S)), point(z(5 * P - S))

    def half(W):
        x, y = W.xy()
        h = x - D * H * (r * s - g)
        c = D * H * (s - r)
        assert y * y == x * (h * h - g * c * c) and x.is_square() and x and y
        # The two conjugate square roots b,b' have product v, sum t0.
        v0 = y / x.sqrt()
        choices = [v for v in (v0, -v0) if (2 * (h + v)).is_square()]
        assert len(choices) == 1
        v = choices[0]
        a0 = -y / v
        t0 = (2 * (h + v)).sqrt()
        assert a0 * a0 == x and t0 and (t0 * t0 / 4 + g * c * c / (t0 * t0) == h)
        for t1 in (t0, -t0):
            j = a0 * t1 + v
            R = E(x + j, -y - (a0 + t1) * j)
            assert R + R == W
            yield R

    def bits(v):
        output = []
        for p, r0, s0, lam, _ in rows[ix]:
            assert ZZ(p).is_prime(proof=True)
            L = GF(p)
            h = L(r0) / L(cm) + L(s0) / L(cn)

            def red(c):
                return c.polynomial().change_ring(L)(h)

            assert red(r) == r0 and red(s) == s0 and L(g.denominator()) != 0
            aa, bb = red(A), red(B)
            assert bb * (aa * aa - 4 * bb)
            lam = L(lam)
            assert not lam * (lam * lam + aa * lam + bb)
            row = []
            for Q in v:
                x, y = map(red, Q.xy())
                assert y * y == x * (x * x + aa * x + bb)
                q = x - lam if x != lam else 3 * lam * lam + 2 * aa * lam + bb
                assert q
                row.append(ZZ(q ** ((p - 1) // 2)) == p - 1)
            output.append(row)
        return matrix(GF(2), output)

    rank = []
    seen = []
    for e1, e2 in itertools.product([1, -1], repeat=2):
        Q1, Q2 = e1 * Pp, e2 * Pm
        Rt = list(half(Q1 - Q2))
        assert Rt[0] - Rt[1] == T
        for R in Rt:
            mat = bits([P0, Q1, R, T])
            assert mat.det()
            rank.append(mat.rank())
            ref = matrix(GF(2), [[int(k) for k in row[-1]] for row in rows[ix]])
            assert all(mat.column(k) == ref.column(k) for k in [0, 1, 3])
            diff = mat.column(2) + ref.column(2)
            matches = [
                (a, b)
                for a, b in itertools.product([0, 1], repeat=2)
                if diff == a * ref.column(1) + b * ref.column(3)
            ]
            assert len(matches) == 1
            seen += matches
    assert set(seen) == set(itertools.product([0, 1], repeat=2))
    print("direct halves, every sign, all ranks", rank, flush=True)
