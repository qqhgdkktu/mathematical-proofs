"""Verify the second pairing, including both signs of the local roots."""

from local import Place, real_tests, first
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
    S,
    D,
    W,
    su,
    Pset,
    trivial_outside,
)

lift = read("cones.json")
assert len(lift["twists"]) == 21


# Identify variables on Fisher's split pair of cones.
def inst(i):
    d = D[i]
    x, y, z = vec(read("conic1.json")[i])
    assert x * x == d * y * y + q * z * z and z
    h = field(lift["twists"][i])
    su(h)
    real_tests(d, x, h)
    ideal = K.ideal(z)
    for p in S:
        if not ideal.norm().valuation(p):
            continue
        for t in K.primes_above(p):
            ideal /= t ** z.valuation(t)
    w = field(read("coordinates.json")["shifts"][i])
    assert w.is_integral() and (w * y - x) in ideal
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


curves = [inst(i) for i in range(21)]
print(
    "Support size %d, 21 parameter identities, 42 tangent points, all integrality checks passed."
    % len(Pset),
    flush=True,
)


out = read("out2.json")
extra = read("others.json")
assert len(out) == 90 and len(extra) == 69
data = {(p, i): (U, mat) for p, i, U, mat in out}
data.update({(p, i): (U, None) for p, i, U in extra})
assert set(data) == set(Pset) and len(data) == 159
res = matrix(GF(2), 21, 32)
for ind, key in enumerate(sorted(data)):
    U0, M = data[key]
    p, idx = key
    L = Place(Pset[key])
    w = [L.cls(x) for x in W]
    assert len(U0) == 21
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
        assert row == (M[i] if M is not None else [0] * 32), (p, idx, i, row, M[i])
        rows.append(row)
    res += matrix(GF(2), rows)
    if ind % 20 == 0:
        print("place", ind + 1, p, idx, flush=True)
M = first()
U = M.right_kernel().basis_matrix()
Q = res * U.transpose()
print(
    "Ranks",
    M.rank(),
    res.rank(),
    Q.rank(),
    "left/right kernels",
    Q.left_nullity(),
    Q.right_nullity(),
)
assert Q[:19, list(range(16)) + [17, 18, 19]].det()
assert Q.rank() == 19 and Q.left_nullity() == 2 and Q.right_nullity() == 5
print("pivot columns", Q.pivots(), "pivot rows", Q.transpose().pivots(), flush=True)
