"""Second implementation of the two tangent calculations, using PARI."""

from collections import Counter
import json
from functools import lru_cache

from selmer012 import (
    DATA,
    P,
    element,
    finite_code,
    integral,
    lists,
    models,
    nf,
    poly,
    primes,
    real_codes,
    rowspace,
    s_unit,
    support,
)


def rd(name):
    return json.loads((DATA / (name + ".json")).read_text())


d = rd("coordinates")
ws = list(map(element, d["shifts"]))
g = element(d["gamma"])
g0 = element(d["gamma0"])
(A, B), (a, b) = models
q0 = b / g0**2
q = 16 * B / g**2
assert q.lift().poldegree() == q0.lift().poldegree() == 0
q, q0 = [int(z.lift().polcoef(0)) for z in (q, q0)]
assert g0**2 * q0 == b and g**2 * q == 16 * B and q > 0 and q0 > 0
W, D = lists
place_index = {}
for p, k, marker in d["labels"]:
    x = element(marker)
    (j,) = [
        i for i, t in enumerate(nf.idealprimedec(p)) if not x or nf.nfeltval(x, t) > 0
    ]
    place_index[p, k] = j
assert sorted((p, j) for (p, k), j in place_index.items()) == [
    (p, j) for p in primes for j in range(len(nf.idealprimedec(p)))
]
c0, c1 = [[[element(z) for z in pt] for pt in rd("conic" + str(i))] for i in [0, 1]]
assert all(x * x == d * y * y + q0 * z * z for d, (x, y, z) in zip(W, c0))
cones = rd("cones")


def primitive(arr):
    for x in arr:
        integral(x)
    ideal = nf.idealhnf(0)
    for x in arr:
        ideal = nf.idealadd(ideal, x)
    support(nf.idealnorm(ideal))


for pt in c0:
    primitive(pt)


def evalq(Q, p):
    x, y = p
    return Q[0] * x * x + Q[1] * x * y + Q[2] * y * y


def det(Q):
    return Q[0] * Q[2] - Q[1] * Q[1] / 4


real = list(real_codes())


def build(i):
    d = D[i]
    x, y, z = c1[i]
    h = element(cones["twists"][i])
    s_unit(h)
    assert z and x * x == d * y * y + q * z * z
    w = ws[i]

    def forms(ell, m):
        u, v = ell + w * m / z, m / z
        X = x * (u * u + d * v * v) - 2 * d * y * u * v
        Y = 2 * x * u * v - y * (u * u + d * v * v)
        Z = z * (d * v * v - u * u)
        assert X * X == d * Y * Y + q * Z * Z
        f, g1, j = (g * g * X - a * g * Z) / d, 2 * g * Z, g * g * Y
        assert j * j == d * f * f + a * f * g1 + b / d * g1 * g1
        return f / h, g1 / h

    F, G = [(u, w - u - v, v) for u, v, w in zip(forms(1, 0), forms(0, 1), forms(1, 1))]
    assert det(F) == -4 * g * g * b / d / h**2 and det(G) == -4 * g * g * d / h**2
    T0, T1, T2 = F
    U0, U1, U2 = G
    r = (T0 * U2 - T2 * U0) ** 2 - (T0 * U1 - T1 * U0) * (T1 * U2 - T2 * U1)
    s_unit(r)
    for sg in real:
        assert sg(b) == 0
        if sg(d):
            assert not sg(det(F)) and not sg(det(G))
        else:
            assert not sg(x * h)
            assert all(not sg(f) for f in [x * x - d * y * y])
    out = []
    for j, Q in enumerate((F, G)):
        pt = [element(t) for t in cones["points"][i][j]]
        primitive(pt)
        primitive(Q)
        s_unit(det(Q))
        assert pt[2] and evalq(Q, pt[:2]) == pt[2] ** 2
        out.append((Q, pt))
    return out


pairs = [build(i) for i in range(len(D))]
print(
    "All 21 parametrizations, 42 conics, 32 tangent points and 84 real lift tests passed"
)
assert all(not sg(d) for d in W for sg in real)
T = {(p, k): (dirs, arr) for p, k, dirs, arr in rd("out0")}
N = {(p, k): (dirs, arr) for p, k, dirs, arr in rd("out2")}
N.update({(p, k): (dirs, None) for p, k, dirs in rd("others")})
assert set(N) == set(place_index) and len(T) == 90 and len(N) == 159
t = [0] * 32
n = [0] * 21
stats = Counter()
for p, k in sorted(place_index):
    pr = nf.idealprimedec(p)[place_index[p, k]]

    def norm(x):
        return x * x.lift().denominator() ** 2

    def power(pr, x, n):
        if p == 2:
            return nf.nfislocalpower(pr, norm(x), n)
        v = val(x)
        return v % 2 == 0 and nf.nfmodpr(x / pi**v, mp).issquare()

    mp = nf.nfmodprinit(pr)
    code, pi = finite_code(p, pr)

    def val(x):
        return int(nf.nfeltval(x, pr)) if x else 1000000000

    def sqrtcert(x):
        assert x and power(pr, x, 2)
        m = val(x)
        assert m % 2 == 0
        u = x / pi**m
        if p == 2:
            rep = next(a for a in range(1, 64, 2) if val(u - a * a) >= 6)
        else:
            rep = nf.nfmodprlift(nf.nfmodpr(u, mp).sqrt(), mp)
        z = pi ** (m // 2) * rep
        assert val(z * z - x) >= m + (6 if p == 2 else 1)
        return z

    reps = {}

    def cls(x):
        c = code(x)
        if c in reps:
            assert power(pr, x * reps[c], 2)
        else:
            assert all(not power(pr, x * z, 2) for z in reps.values())
            reps[c] = norm(x)
        return c

    labels = [cls(d) for d in W]

    @lru_cache(None)
    def packed(c):
        return sum(
            int(nf.nfhilbert(reps[c], reps[label], pr) == -1) << i
            for i, label in enumerate(labels)
        )

    def select(m, y):
        if not y:
            stats["zero-square"] += 1
            return packed(cls(m))
        z = sqrtcert(y)
        c = min((m + z, m - z), key=val)
        # With v(z^2-y)>=2v(z)+6 at 2, the precision in z is v(z)+5.
        # With v(z^2-y)>2v(z) at odd p it is v(z)+1.
        assert c and val(c) <= val(z) + (p == 2)
        if not m * m - y:
            stats["coincident"] += 1
        return packed(cls(c))

    if (p, k) in T:
        dirs, arr = T[p, k]
        assert packed(cls(P(q0).Mod(poly))) == 0
        for i, (d, (x, y, z), coords, row) in enumerate(zip(W, c0, dirs, arr)):
            ell, m = map(element, coords)
            assert ell or m
            if not m:
                stats["first-infinity"] += 1
            E = d * ell**4 + A * ell * ell * m * m + B / d * m**4
            assert not E or power(pr, E, 2)
            X = 2 * d * ell * ell + A * m * m
            Z = g0 * m * m
            U = x * X - q0 * z * Z
            V = 4 * d * d * y * y * E
            assert U * U - V == q0 * (z * X - x * Z) ** 2
            val0 = select(U, V)
            assert val0 == sum(j << ii for ii, j in enumerate(row)), ("first", p, k, i)
            t[i] ^= val0
            stats["T"] += 1
    else:
        assert not any(labels)
    dirs, arr = N[p, k]
    if arr is None:
        assert not any(labels)
    for i, coords in enumerate(dirs):
        L, M = map(element, coords)
        tot = 0
        for Q, (x, y, z) in pairs[i]:
            assert packed(cls(-det(Q))) == 0
            V = evalq(Q, [L, M])
            U = (evalq(Q, [x + L, y + M]) - z * z - V) / 2
            assert V and U * U - z * z * V == -det(Q) * (x * M - y * L) ** 2
            tot ^= select(U, z * z * V)
        expected = 0 if arr is None else sum(j << ii for ii, j in enumerate(arr[i]))
        assert tot == expected, ("second", p, k, i)
        n[i] ^= tot
        stats["N"] += 1
print(stats)
print("ranks", len(rowspace(t)), len(rowspace(n)), len(rowspace(t + n)))
assert (len(rowspace(t)), len(rowspace(n)), len(rowspace(t + n))) == (8, 20, 27)
assert all(
    (row & v).bit_count() % 2 == 0 for row in t + n for v in [3727293168, 367671276]
)
print("Ranks, both masks verified")
