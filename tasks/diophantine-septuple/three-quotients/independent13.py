"""Independent V13 test adapted from ../quadratic3457/mumford_check.py.
The sum D0+D1 is in the formal disk. The recorded descent dimension is 8.
"""

import functools
import json
import operator
from fractions import Fraction
from pathlib import Path

from sage.all import (
    GF,
    QQ,
    ZZ,
    EllipticCurve,
    HyperellipticCurve,
    PolynomialRing,
    Qp,
    block_diagonal_matrix,
    hilbert_symbol,
    kronecker_symbol,
    matrix,
    prod,
    vector,
)

if not __debug__:
    raise RuntimeError("Enable assertions.")
src = Path(__file__).resolve().parent
h = 13
label = "V13"
E0 = EllipticCurve([0, 601, 0, -4469256, 2857971600])
u = [(h * E0(0, 53460) + j * E0(1296, 15876))[0] / 1485 for j in range(3)]
T = [u[0], -QQ(55) / 36, -QQ(27) / 20, u[2], QQ(5) / 9, u[1]]
packet = json.loads((src / "packets/13-1.json").read_text())
W = [ZZ(packet["roots"][i]) for i in [0, 1, 2, 4, 3]]
p = ZZ(83)
assert p.is_prime() and p > 11
F = GF(p)
V = (W[3] - W[4]) / (1 / T[4] - 1 / T[3])
U = W[3] + V / T[3]
L = (V**5 / prod(T[:5])).sqrt()
assert len(W) == len(set(W)) == 5
assert all(h in ZZ for h in (U, V, L)) and L > 0
assert all(U - V / t == a for t, a in zip(T, W))
assert len(T) == len(set(T)) == 6 and all(T)
assert all((1 + t * u).is_square() for t in T for u in T if t != u)
X = PolynomialRing(QQ, "x").gen()
f = prod(X - z for z in W)
a, b, c = f[4], f[3], f[2]
assert f(U) == L * L
w1 = U + T[5] * V
z1 = f(w1).sqrt()
E = EllipticCurve([0, 601, 0, -4469256, 2857971600])
discJ = ZZ(2**8 * f.discriminant())
discE = ZZ(E.discriminant())
indices = {"V3": 3, "V5": 5, "S3457": 5, "V7": 7, "V9": 9, "V11": 11}
if label in indices:
    base, shift = E(0, 53460), E(1296, 15876)
    assert {(indices[label] * base + j * shift)[0] / 1485 for j in range(3)} == {
        T[i] for i in (0, 3, 5)
    }


def kum(A):
    # Mumford divisor x^2-s*x+r, u*x+v. Scalar g is propagated separately.
    s, r, u, _v, g = A
    h = u * u - c - s * b - s * s * a - s * (s * s - r)
    return g, g * s, g * r, g * h


def twice(A):
    # Interpolate f = Y^2 modulo D^2, D = x^2 - s*x + r,
    # Y = u*x + v + (q*x + j)*D. Then D' = (Y^2 - f) / (q*D)^2.
    s, r, u, v, g = A
    den = r * u * u + s * u * v + v * v
    h2 = a + s
    h1 = b + s * h2 - r
    h0 = c - u * u + s * h1 - r * h2
    t1 = h1 + h2 * s + s * s - r
    t0 = h0 - r * (h2 + s)
    assert den
    q = (v * t1 - u * t0) / (2 * den)
    j = ((u * s + v) * t0 + r * u * t1) / (2 * den)
    assert q
    h = (1 - 2 * q * j) / (q * q)
    k = (j * j + 2 * q * u - a - 2 * s) / (q * q)
    m = j + (h - s) * q
    return (
        h,
        k,
        k * q - m * h - u - r * q + s * j,
        m * k - v - r * j,
        g**4 * (4 * q * den) ** 2,
    )


def first(K, t, sign):
    # Return the homogeneous double of a primitive rational lift or,
    # when t=p, the double of the indicated local theta lift.
    if sign == 0:
        w = U + V * t
        scale = (w * w).denominator()
        if t in (0, T[5]):
            y = K(f(w).sqrt())
        else:
            assert t == p and K.prime() == p
            y = K(f(w)).sqrt()
            if F(y) != F(L):
                y = -y
        u = K(f.derivative()(w)) / (2 * y)
        w = K(w)
        return 2 * w, w * w, u, y - w * u, 4 * y * y * K(scale) ** 4
    assert sign in (1, -1) and t == 0
    u = (sign * z1 - L) / (w1 - U)
    v = L - U * u
    s, r = U + w1, U * w1
    assert (f - (u * X + v) ** 2) % (X**2 - s * X + r) == 0
    g = ZZ(1)
    for z in kum((s, r, u, v, QQ(1))):
        g = g.lcm(z.denominator())
    return twice(tuple(K(z) for z in (s, r, u, v, g)))


def log_unit(z):
    assert z.precision_absolute() >= 2 and z.valuation() == 0
    return -F((pow(int(z.lift()), p - 1, p * p) - 1) // p)


def orbit(order):
    # First kill the 2-primary part, then return to the same disk.
    e = max(1, int(order.valuation(2)))
    odd = order // order.gcd(ZZ(2**e))
    assert odd > 1 and order % p
    for i in range(1, int(odd) + 1):
        for sign in (1, -1):
            lam = sign * 2**i
            if (lam - 1) % odd == 0:
                assert F(lam) ** 2 != 1
                return e, i, sign
    raise AssertionError("No period found.")


def periods():
    assert all(z.valuation(p) == 0 for z in (discJ, discE, V, L, z1))
    C = HyperellipticCurve(f.change_ring(F))
    J = C.jacobian()(F)
    d0 = J(C(F(U), F(L)))
    d1 = J(C(F(w1), F(z1)))
    e0 = E.change_ring(F)(0, 53460)
    n0, n1, nE = map(ZZ, (d0.order(), d1.order(), e0.order()))
    nJ = n0.lcm(n1)
    assert n0 * d0 == n1 * d1 == J(0) and (nE * e0).is_zero()
    print(label, "p", p, "orders D0,D1,P", n0, n1, nE)
    print("Doublings (initial, period, sign) for J and E", orbit(nJ), orbit(nE))
    return orbit(nJ), orbit(nE)


def interp(z, lam, e):
    # z_i = 4^e*H*lam^(2i) + b*lam^i + c for i = 0,1,2.
    q = F(lam)
    return (z[2] - (q + 1) * z[1] + q * z[0]) / (4**e * q * (q - 1) ** 2 * (q + 1))


def jtest(K, rule, t, sign=0):
    e, period, orientation = rule
    lam = orientation * 2**period
    R = first(K, t, sign)
    for _ in range(e - 1):
        R = twice(R)
    rows = [R]
    for _ in range(2):
        for _ in range(period):
            R = twice(R)
        rows.append(R)
    remain = min(w.precision_absolute() for row in rows for w in row)
    assert remain >= 2
    assert all(min(u.valuation() for u in kum(row)) == 0 for row in rows)
    # Correct the middle sign before reading the divisor in the disk.
    s, r, u, v, _g = rows[0]
    for i, (ss, rr, uu, vv, _) in enumerate(rows[1:], 1):
        assert (
            min(
                z.valuation()
                for z in (
                    s - ss,
                    r - rr,
                    u - orientation**i * uu,
                    v - orientation**i * vv,
                )
            )
            >= 1
        )
    logs = [log_unit(row[4]) for row in rows]
    H = interp(logs, lam, e)
    ds, dr = F((rows[1][0] - s) / p), F((rows[1][1] - r) / p)
    den = F(r * u * u + s * u * v + v * v)
    scale = 2**e * (F(lam) - 1)
    A = (F(v) * ds + F(u) * dr) / (den * scale)
    B = (F(u * r + s * v) * ds - F(v) * dr) / (den * scale)
    return H, (F(L / V) * A, F(L / V**2) * (B - F(U) * A)), logs, remain


def etest(rule, t):
    e, period, orientation = rule
    lam = orientation * 2**period
    K = Qp(p, prec=70)
    x = K(1485 * t)
    y = (x**3 + 601 * x**2 - 4469256 * x + 2857971600).sqrt()
    if F(y) != F(53460):
        y = -y
    z = K(1)
    rows = []
    for i in range(1, e + 2 * period + 1):
        slope = (3 * x * x + 1202 * x - 4469256) / (2 * y)
        X1 = slope * slope - 601 - 2 * x
        x, y, z = X1, slope * (x - X1) - y, z**4 * 4 * y * y
        if i >= e and (i - e) % period == 0:
            rows.append((x, y * orientation ** len(rows), z))
    assert all(
        (rows[i][j] - rows[0][j]).valuation() >= 1 for i in (1, 2) for j in (0, 1)
    )
    logs = [log_unit(row[2]) for row in rows]
    d = F((rows[1][0] - rows[0][0]) / p / rows[0][1]) / F(2**e * (lam - 1))
    return interp(logs, lam, e), d, logs


def reconstruct(lo, d, n, bound):
    hi = lo + QQ(d) / (3 * 4**n)
    assert (hi - lo) * bound**2 < 1
    h = QQ(Fraction(str((lo + hi) / 2)).limit_denominator(int(bound)))
    assert lo <= h <= hi and h.denominator() <= bound
    return h


def local_mu(ell, d, t, sign, elliptic=False):
    # Keep the entire homogeneous scale, including its growing valuation.
    # Check absolute precision before extracting the minimum. No table lookup.
    K = Qp(ell, prec=max(700, 20 * d))
    if elliptic:
        x, y, z = K(0), K(53460), K(1)
    else:
        R = first(K, t, sign)
    last = 0
    for n in range(1, 22):
        if elliptic:
            slope = (3 * x * x + 1202 * x - 4469256) / (2 * y)
            X1 = slope * slope - 601 - 2 * x
            x, y, z = X1, slope * (x - X1) - y, z**4 * 4 * y * y
            vals = z, x * z
        else:
            if n > 1:
                R = twice(R)
            vals = kum(R)
        assert all(w.precision_absolute() > last * 4 + d for w in vals)
        cur = min(w.valuation() for w in vals)
        assert 0 <= cur - 4 * last <= d
        last = cur
    bound = max(2, d if elliptic else d * d // 3)
    return reconstruct(QQ(last) / 4**n, d, n, bound)


def descent():
    primes = sorted(ZZ(q) for q in packet["selmer"] if q != "0")
    assert all(q.is_prime() for q in primes)
    for delta in (discJ, discE):
        assert prod(q ** delta.valuation(q) for q in primes) == abs(delta)
    assert len(primes) >= 1 and {int(q) for q in packet["selmer"]} == set([0] + primes)
    F2 = GF(2)
    classes = [-1] + primes

    def place(q):
        if not q:

            def bits(x):
                return [int(x < 0)]
        else:
            if q == 2:
                basis = (-1, 2, 5)
            else:
                ns = ZZ(2)
                while kronecker_symbol(ns, q) != -1:
                    ns += 1
                basis = (ns, q)

            def bits(x):
                return [(1 - hilbert_symbol(x, h, q)) // 2 for h in basis]

        chars = matrix(F2, [bits(m) for m in classes])
        rows = []
        for t in map(QQ, packet["selmer"][str(q)]):
            if q:
                assert Qp(q, prec=20)(f(t)).is_square()
            else:
                assert f(t) >= 0
            z = [(t - r) if t != r else f.derivative()(r) for r in W]
            assert not any(bits(prod(z)))
            rows.append(functools.reduce(operator.iadd, [bits(u) for u in z[:4]], []))
        B = matrix(F2, rows)
        assert B.rank() == 2 * chars.ncols()
        C = block_diagonal_matrix([chars] * 4)
        return C, C * B.right_kernel().basis_matrix().transpose()

    def concat(xs):
        ans = xs[0]
        for mat in xs[1:]:
            ans = ans.augment(mat)
        return ans

    parts = [place(q) for q in [0] + primes]
    G, equations = [concat([row[i] for row in parts]) for i in (0, 1)]
    assert G.rank() == 4 * len(classes) and equations.rank() == 4 * len(classes) - 8
    print("Localization", G.dimensions(), "rank", G.rank())
    print(
        "Descent equations",
        equations.dimensions(),
        "rank",
        equations.rank(),
        "kernel",
        equations.left_kernel().dimension(),
    )
    P = E(0, 53460)
    gens = E.gens(proof=True, use_database=False)
    assert E.rank(proof=True, use_database=False) == len(gens) == 1
    assert 6 * gens[0] in (6 * P, -6 * P) and E.torsion_subgroup().order() == 12
    print("E rank 1, torsion order 12, 6G = +/-6P for a generator G.")


def run():
    jrule, erule = periods()
    descent()
    K = Qp(p, prec=300)
    labels = ["D0", "D1", "D0+D1", "D0-D1", "E"]
    params = [(0, 0), (T[5], 0), (0, 1), (0, -1), (0, 0)]
    mu, corr = {}, []
    for name, (t, sign) in zip(labels, params):
        elliptic = name == "E"
        disc = discE if elliptic else discJ
        vals = {}
        for q0 in packet["selmer"]:
            if q0 == "0":
                continue
            ell = ZZ(q0)
            d = disc.valuation(ell)
            if not d:
                continue
            h = local_mu(ell, d, t, sign, elliptic)
            if h:
                vals[str(ell)] = str(h)
        mu[name] = vals
        corr.append(sum(log_unit(K(int(q))) * F(QQ(h)) for q, h in vals.items()))
    assert mu == json.loads((src / "v13/mu.json").read_text())
    print("Nonzero corrections", [len(mu[name]) for name in labels], "logs/p", corr)
    # Here D0+D1 already reduces to the origin. Read its last unit
    # directly in the formal disk, using an integral primitive lift.
    assert T[5].valuation(p) > 0 and F(z1) == -F(L)
    u = (z1 - L) / (w1 - U)
    v = L - u * U
    coords = kum((U + w1, U * w1, u, v, QQ(1)))
    scale = ZZ(1)
    for z in coords:
        scale = scale.lcm(z.denominator())
    lift = [z * scale for z in coords]
    assert all(t.valuation(p) >= 2 for t in lift[:-1]) and lift[-1].valuation(p) == 0
    direct = log_unit(K(lift[-1]))
    J = [jtest(K, jrule, t, j) for t, j in [params[0], params[1], params[3], (p, 0)]]
    J.insert(
        2,
        (
            direct,
            tuple(x + y for x, y in zip(J[0][1], J[1][1])),
            [direct],
            K.precision_cap(),
        ),
    )
    ell = [etest(erule, t) for t in (0, p)]
    for name, (h, ab, logs, remain) in zip(labels[:4] + [f"D({p})"], J):
        print(name, "unit logs/p", logs, "local/p", h, "Lie/p", ab, "digits", remain)
    for name, (h, d, logs) in zip(["P", f"P({p})"], ell):
        print(name, "unit logs/p", logs, "local/p", h, "Lie/p", d)
    hs = [row[0] - t for row, t in zip(J[:4] + [ell[0]], corr)]

    assert hs[2] + hs[3] == 2 * (hs[0] + hs[1])
    tang = matrix(F, [J[0][1], J[1][1]]).transpose()
    assert tang.det() and ell[0][1]
    r, s = tang.solve_right(vector(F, [1, 0]))
    t = 1 / (36 * ell[0][1])
    jg = 2 * r * hs[0] + s * (hs[2] - hs[0] - hs[1])
    eg = 2 * t * hs[4]
    jl = J[4][0] - J[0][0]
    el = ell[1][0] - ell[0][0]
    obstruction = jg - 2 * eg - jl + 2 * el
    print("Heights/p", hs, "coefficients", (r, s, t))
    print("Global slopes", jg, eg, "local slopes", jl, el, "obstruction", obstruction)
    assert obstruction != 0
    assert obstruction == 36


if __name__ == "__main__":
    run()
