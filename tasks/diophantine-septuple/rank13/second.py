"""Verify the second pairing, including both signs of the local roots."""

from itertools import product
from sage.all import GF, matrix, vector
from model import (
    K,
    q,
    gamma,
    a,
    b,
    vec,
    field,
    read,
    initial,
    D,
    W,
    small,
    su,
    Pset,
    trivial_outside,
)

lift = read("cones.json")
assert len(lift["twists"]) == 20


# Identify variables on Fisher's split pair of cones.
def inst(i):
    d = D[i]
    x, y, z = vec(initial(1)["conics"][i])
    assert x * x == d * y * y + q * z * z and z
    h = field(lift["twists"][i])
    su(h)
    ideal = K.ideal(z)
    for p in small:
        for t in K.primes_above(p):
            ideal /= t ** z.valuation(t)
    w = ideal.reduce(y.inverse_mod(ideal) * x)
    # The change of variables is (u,v)=(l+w*m/z,m/z).
    T0 = matrix(K, [[1, w / z], [0, 1 / z]])
    F0 = matrix(K, [[x, -d * y], [-d * y, d * x]])
    G0 = matrix(K, [[-z, 0], [0, d * z]])
    H0 = matrix(K, [[-y, x], [x, -d * y]])

    def con(M):
        return T0.transpose() * M * T0

    f = con((gamma**2 * F0 - a * gamma * G0) / d)
    g = con(2 * gamma * G0)
    j = con(gamma**2 * H0)
    assert f.det() == -4 * gamma**2 * b / d and g.det() == -4 * gamma**2 * d
    for m in range(5):
        t = vector(K, [1, m])
        u0 = t * f * t
        v0 = t * g * t
        assert (t * j * t) ** 2 == d * u0 * u0 + a * u0 * v0 + b / d * v0 * v0
    disc = (f[0, 0] * g[1, 1] - f[1, 1] * g[0, 0]) ** 2 - 4 * (
        f[0, 0] * g[0, 1] - f[0, 1] * g[0, 0]
    ) * (f[0, 1] * g[1, 1] - f[1, 1] * g[0, 1])
    su(disc)
    ps = []
    for k, Y in enumerate((f, g)):
        P = vec(lift["points"][i][k])
        assert P[2] and P[:2] * Y * P[:2] == h * P[2] ** 2
        su(Y.det())
        trivial_outside(Y.list())
        trivial_outside(list(P))
        ps.append((Y / h, P))
    return ps


curves = [inst(i) for i in range(20)]
print(
    "Support size %d, 20 parameter identities, 40 tangent points, all integrality checks passed."
    % len(Pset),
    flush=True,
)


class Place:
    def __init__(self, P):
        self.P = P
        self.pi = K.uniformizer(P, "positive")
        self.F = P.residue_field()
        self.e = K(2).valuation(P)
        self.dy = bool(self.e)
        if self.dy:
            assert self.e == 2 and P.residue_class_degree() == 2
            nf = K.pari_nf()
            self.nf = nf
            self.basis = [K(t) for t in nf.nf_get_zk()]
            self.reps = {}
            self.labels = {}
            self.norms = {}
            self.elts = [
                sum(a * b for a, b in zip(u, self.basis))
                for u in product(range(-3, 5), repeat=4)
            ]
            self.squares = {self.key(x * x): x for x in self.elts if not x.valuation(P)}
            assert len(self.squares) == 96
            for x in [K(1), *self.elts]:
                if x.valuation(P) or self.key(x) in self.labels:
                    continue
                k = len(self.reps)
                self.reps[k] = x
                for y in self.squares.values():
                    self.labels[self.key(x * y * y)] = k
            assert len(self.labels) == 3072 and len(self.reps) == 32

    def key(self, x):
        return tuple(
            (int(z.numerator()) * pow(int(z.denominator()), -1, 8)) % 8
            for z in self.nf.nfalgtobasis(x).sage()
        )

    def cls(self, x):
        assert x
        u = x.valuation(self.P)
        r = x / self.pi**u
        if self.dy:
            return 32 * (int(u) % 2) + self.labels[self.key(r)]
        return 2 * (int(u) % 2) + int(not self.F(r).is_square())

    def norms_from(self, s):
        if not s:
            return set(range(64))
        a = self.reps[s % 32] * self.pi ** (s // 32)
        h = set()
        # Norms x^2-a*y^2 from K_P(sqrt(a)). Index two is reached explicitly.
        for t in self.elts:
            h.update([self.cls(t * t - a), self.cls(1 - a * t * t)])
            if len(h) == 32:
                return h
        raise AssertionError(("norms", s, len(h)))

    def hil(self, x, y):
        if self.dy:
            if x not in self.norms:
                self.norms[x] = self.norms_from(x)
            return int(y not in self.norms[x])
        return (
            int((self.P.norm() - 1) // 2) * (x // 2) * (y // 2)
            + (x % 2) * (y // 2)
            + (x // 2) * (y % 2)
        ) % 2

    def tangent(self, Q, V, U):
        y = (U * Q * U) * V[2] ** 2
        n = y.valuation(self.P)
        assert y and n % 2 == 0
        unit = y / self.pi**n
        a = V[:2] * Q * U
        if self.dy:
            z = self.squares[self.key(unit)]
        else:
            assert self.F(unit).is_square()
            z = K(self.F.lift(-self.F(unit).sqrt()))
        z *= self.pi ** (n // 2)
        assert (z * z - y).valuation(self.P) > n + 2 * self.e
        # Choose the sign giving the smaller valuation, reverse ties.
        for _ in range(5):
            arg = min([a - z, a + z], key=lambda t: t.valuation(self.P))
            prec = (z * z - y).valuation(self.P) - z.valuation(self.P) - self.e
            if arg and prec > arg.valuation(self.P) + 2 * self.e:
                return self.cls(arg)
            z = (z + y / z) / 2
        raise AssertionError


out = read("out2.json")
extra = read("others.json")
assert len(out) == 77 and len(extra) == 70
data = {(p, i): (U, mat) for p, i, U, mat in out}
data.update({(p, i): (U, None) for p, i, U in extra})
assert set(data) == set(Pset) and len(data) == 147
res = matrix(GF(2), 20, 27)
for ind, key in enumerate(sorted(data)):
    U0, M = data[key]
    p, idx = key
    L = Place(Pset[key])
    w = [L.cls(x) for x in W]
    assert len(U0) == 20
    if M is None:
        assert not any(w)
    rows = []
    for i, coords in enumerate(U0):
        U = vec(coords)
        ps = curves[i]
        # Independent sign changes affect the tangent value by -det(Q), modulo squares.
        for Q, P in ps:
            disc = L.cls(-Q.det())
            assert all(not L.hil(disc, t) for t in w)
        x, y = [L.tangent(Q, P, U) for Q, P in ps]
        row = [L.hil(x, t) ^ L.hil(y, t) for t in w]
        assert row == (M[i] if M is not None else [0] * 27), (p, idx, i, row, M[i])
        rows.append(row)
    res += matrix(GF(2), rows)
    if ind % 20 == 0:
        print("place", ind + 1, p, idx, flush=True)


def t1(side):
    n = [27, 20][side]
    H = sum(matrix(GF(2), row[3])[:, :n] for row in initial(side)["places"])
    assert H.is_symmetric() and not any(H.diagonal())
    return H


M = t1(0)
Z = t1(1)
assert M.rank() == 4 and not Z
U = M.right_kernel().basis_matrix()
Q = res * U.transpose()
print(
    "Ranks",
    M.rank(),
    Z.rank(),
    res.rank(),
    Q.rank(),
    "left/right kernels",
    Q.left_nullity(),
    Q.right_nullity(),
)
assert Q[:18, :18].det() == 1
assert Q.rank() == 18 and Q.left_nullity() == 2 and Q.right_nullity() == 5
print("pivot columns", Q.pivots(), "pivot rows", Q.transpose().pivots(), flush=True)
