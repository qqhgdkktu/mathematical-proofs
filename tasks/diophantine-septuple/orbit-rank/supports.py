"""Independent check of odd support via two tangent additions."""

from sage.all import QQ, NumberField, gcd, GF, matrix, prod
from residues import bases, fields
import json

L = (-2673, 972, 1100)
if not __debug__:
    raise RuntimeError("Enable assertion checks.")
t = (-QQ(55) / 36, -QQ(27) / 20, QQ(5) / 9, QQ(0))
for j, path in enumerate(bases):
    m, n = fields[j]
    v = QQ["T"].gen()
    K = NumberField((v * v - m - n) ** 2 - 4 * m * n, "theta")
    X = K["X"].gen()
    G = prod(X - z for z in L)

    def read(P):
        return X.parent()([K([QQ(i) for i in coeff]) for coeff in P])

    def dup(x):
        return G.derivative()(x) ** 2 / (4 * G(x)) - 601 - 2 * x

    x4 = dup(dup(X))

    def graph(q, y):
        A = X.parent().quotient(q, "w")
        x = A.gen()
        z = A(y)
        assert z * z == G(x)

        def plus(P, Q):
            if P is None:
                return Q
            if Q is None:
                return P
            x, y = P
            xx, r = Q
            if xx == x and y == -r:
                return None
            if x == xx:
                assert r == y
                slope = G.derivative()(x) / (2 * y)
            else:
                slope = (y - r) / (x - xx)
            a = slope * slope - 601 - x - xx
            b = slope * (x - a) - y
            assert b * b == G(a)
            return a, b

        A2 = plus((x, z), (x, z))
        A4 = plus(A2, A2)
        W = plus(A4, (A(0), A(53460)))
        assert W is not None
        return [i for i in range(4) if W[0] == 1485 * t[i]]

    for key, fn in json.loads(path.read_text()).items():
        print("I", key, flush=True)
        parities = []
        tags = set()
        comm = set()
        for k, (A, B) in enumerate(fn):
            A, B = map(read, (A, B))
            g = gcd(A, B).monic()
            pole = max(2 * A.degree(), 2 * B.degree() + 3 if B else -1)
            row = set()
            if pole % 2:
                assert "3" in key
                row.add("O")
            for q, e in g.factor():
                if e % 2 == 0 or q.divides(G):
                    continue
                assert q.divides(x4.denominator()) and "3" in key
                comm.add(q)
                row.add((q, None))
            A, B = A // g, B // g
            N = A**2 - G * B**2
            assert N and gcd(A, B).degree() == 0
            for q, e in N.factor():
                if e % 2 == 0:
                    continue
                assert gcd(B, q).degree() == 0
                y = (-A * B.inverse_mod(q)) % q
                idx = graph(q, y)
                assert len(idx) == 1 and str(idx[0]) in key
                row.add((q, y))
                tags.add(q)
            parities.append(row)
        assert not tags.intersection(comm)
        vs = list(set().union(*parities))
        M = matrix(GF(2), [[int(v in s) for v in vs] for s in parities])
        print(
            "odd supports",
            len(vs),
            "parity rank",
            M.rank(),
            "parities:",
            [len(s) for s in parities],
            flush=True,
        )
        assert M.rank() == len(fn) - 2
