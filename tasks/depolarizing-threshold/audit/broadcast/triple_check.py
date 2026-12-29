"""Exact check of the permutation-twirled three-qubit broadcaster.
Run python -B triple_check.py"""

import sympy as s
from sympy.physics.wigner import clebsch_gordan as cg

K = s.Rational(3, 2)
H = s.Rational(1, 2)
t = s.Rational(169, 250)
a = (1 + t) / 2
b = 1 - a
h = 2 * a * b
assert t * (1 + 5 * t**2) / (3 * (1 + t**2)) < s.Rational(2, 3) and 5 * t / 4 <= 1


def highest(J):
    """Output spins 3/2, 3/2 coupled first to J, and with environment 3/2 to 3/2."""
    D = {}
    for i in range(4):
        for j in range(4):
            m = 3 - i - j
            if -J <= m <= J and abs(K - m) <= K:
                k = m
                D[i, j, k] = cg(K, K, J, K - i, K - j, m) * cg(J, K, K, m, K - m, K)
    return D


def ov(A, B):
    return s.simplify(sum(v * B.get(k, 0) for k, v in A.items()))


def ladder(A, spins, raising):
    D = {}
    for k, v in A.items():
        for i, j in enumerate(spins):
            l = k[i]
            if raising:
                a = l * (2 * j - l + 1)
                m = l - 1
            else:
                a = (l + 1) * (2 * j - l)
                m = l + 1
            if a:
                label = k[:i] + (m,) + k[i + 1 :]
                D[label] = D.get(label, 0) + s.sqrt(a) * v
    return {k: s.simplify(x) for k, x in D.items() if s.simplify(x) != 0}


def check(A, spins):
    assert all(sum(spins) - sum(k) == K for k in A)
    assert not ladder(A, spins, True) and ov(A, A) == 1
    ret = [A]
    for s2 in (3, 4, 3):
        D = {k: s.simplify(x / s.sqrt(s2)) for k, x in ladder(A, spins, False).items()}
        assert ov(D, D) == 1
        ret.append(D)
        A = D
    assert not ladder(A, spins, False)
    return ret


def marginal(A, B, i, n):
    return s.Matrix(
        [
            s.simplify(sum(v * B.get(k, 0) for k, v in A.items() if k[i] == j))
            for j in range(n)
        ]
    )


def mixtures(members, C, spins):
    assert C == C.T and s.trace(C) == 1 and C.is_positive_definite
    Ws = [check(v, spins) for v in members]
    for i, w in enumerate(Ws):
        for j in range(i):
            assert all(ov(wi, wj) == 0 for wi in w for wj in Ws[j])
    ans = []
    for site in (0, 1):
        dim = int(2 * spins[site] + 1)
        M = s.zeros(dim, 1)
        for i, v in enumerate(members):
            for j, u in enumerate(members):
                M += C[i, j] * marginal(v, u, site, dim)
        ans.append(s.simplify(M))
    return ans


A1 = {(1, 0, 0): H, (0, 1, 0): -s.sqrt(3) / 2}
A2 = {
    (1, 0, 0): s.sqrt(3) / (2 * s.sqrt(5)),
    (0, 1, 0): 1 / (2 * s.sqrt(5)),
    (0, 0, 1): -2 / s.sqrt(5),
}
v = s.Rational(19, 20)
c = (3 * (1 - v) / 4 + v / 20 - b) * 2 * s.sqrt(s.Rational(5, 3))
p = 1 - 4 * v / 5 - b
mixed, low = mixtures([A1, A2], s.Matrix([[1 - v, c], [c, v]]), (K, H, H))
assert low == s.Matrix([a, b]) and mixed == s.Matrix([1 - p, p, 0, 0])
W = [highest(j) for j in (3, 1, 2)]
for j, op in enumerate(W):
    for (x, y, z), q in op.items():
        assert op.get((y, x, z), 0) == q * (-1 if j == 2 else 1)
dist = s.Matrix([a**3, a * a * b, a * b * b, b**3])
X, Y, Z = [marginal(u, u, 0, 4) for u in W]
C = marginal(W[0], W[1], 0, 4)
r, u, c, d = s.Matrix.hstack(X, Y, 2 * C, Z).inv() * (dist - h * mixed) / t**2
M = s.Matrix([[r, c, 0], [c, u, 0], [0, 0, d]])
A, B = mixtures(W, M, (K, K, K))
assert h * mixed + t**2 * A == dist and A == B
print("marginal columns", X.T, Y.T, Z.T, C.T)
print("coefficient matrix", M, "top minor", r * u - c * c)
print("PASS exact triples")
