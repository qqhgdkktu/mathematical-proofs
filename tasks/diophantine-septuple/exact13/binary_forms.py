"""Exact certificate for a nonzero binary-quartic Cassels--Tate pairing.

Run with Python 3 and cypari2. The six input files under data/ are the
three quartics g0, g1, k3 and their local projective witnesses loc0,
loc1, loc3. No Selmer matrix or previously calculated pairing is read.
The calculation uses Theorem 3.1 and Remarks 3.2 and 3.3 of T. Fisher,
arXiv:2208.14977. It verifies one pairing on Sel^2. The projection to
an isogeny Selmer group and the rank bound require separate arguments.
"""

import json
from fractions import Fraction as F
from functools import reduce
from itertools import permutations
from math import gcd, isqrt
from pathlib import Path

from cypari2 import Pari

if not __debug__:
    raise RuntimeError("Run with assertion checks enabled.")

DATA = Path(__file__).resolve().parent / "data"
P = Pari()
P.allocatemem(1 << 28, silent=True)
pol = P("x^4-x^3-98*x^2-384*x-384")
assert pol.polisirreducible() and P.nfdisc(pol) == 1334025
nf = P.nfinit(pol)
assert list(nf.nf_get_sign()) == [4, 0]
w = P("x").Mod(pol)
W = P.varhigher("t")


def load(name):
    return json.loads((DATA / (name + ".json")).read_text())


def rat(n):
    f = F(n)
    return P(f.numerator) / f.denominator


def elem(coeffs):
    assert len(coeffs) == 4
    return sum(rat(y) * w**i for i, y in enumerate(coeffs))


def add(U, V):
    x, y = U
    u, v = V
    assert x != u or U == V
    slope = (3 * x * x + 1202 * x - 4469256) / (2 * y) if x == u else (y - v) / (x - u)
    x1 = slope * slope - 601 - x - u
    return x1, slope * (x - x1) - y


r = elem(["30/49", "-145/392", "-45/784", "5/784"])
s = elem(["-50/9", "-635/216", "-55/432", "5/144"])
e, f = rat("375/343"), rat("275/243")
assert r * r == e and s * s == f


def model():
    # z=X/1485 on Y^2=(X+2673)(X-972)(X-1100), u=z(13P+2S).
    T = (F(0), F(53460))
    S = (F(1296), F(15876))
    for x, y in (T, S):
        assert y * y == (x + 2673) * (x - 972) * (x - 1100)
    U = add(T, add(T, T))
    U = add(U, U)
    U = add(T, add(U, U))
    assert add(S, S) == (S[0], -S[1])
    u = add(U, add(S, S))[0] / 1485
    a0, a1, a2 = F(-55, 36), F(-27, 20), F(5, 9)
    assert e == rat((a2 - a0) / (a2 - a1)) and f == rat(a0 / a1)
    g = (u - a0) / (u - a1)
    G, H = g.numerator, g.denominator
    v = isqrt(H - G)
    assert v * v == H - G > 0
    c = (1 - r) * (1 - s)
    A = -2 * c * (H * r * s - G)
    B = c * c * (e * H - G) * (f * H - G)
    D = c * (1 - rat(g))
    scale = (P(H) / v) ** 2
    assert A == scale * (-2 * D * (r * s - rat(g)))
    assert B == scale**2 * D**2 * (e - rat(g)) * (f - rat(g))
    # (x,y) -> (9x+3A,27y) identifies the model with Fisher's E_{I,J}.
    return A, B


a, b = model()
delta = a * a - 4 * b
invariant_I = a * a - 3 * b
J = -2 * a**3 + 9 * a * b
D = 4 * invariant_I**3 - J * J
assert D == 27 * b * b * delta and D
X = 9 * W + 3 * a
assert X**3 - 27 * invariant_I * X - 27 * J == 27**2 * W * (W * W + a * W + b)
gs = [list(map(elem, load(name))) for name in ("g0", "g1", "k3")]
raw = [load(name) for name in ("loc0", "loc1", "loc3")]
primes = sorted({p for p, t, pt in raw[0]})
assert {2, 3, 5, 7, 11, 13, 17, 19, 23} <= set(primes)
assert all(P(p).isprime() for p in primes)
places = {p: list(nf.idealprimedec(p)) for p in primes}
assert len(primes) == 67 and sum(map(len, places.values())) == 159


def denom(x):
    d = P(1)
    for c in nf.nfalgtobasis(x):
        d = d.lcm(c.denominator())
    return d


def strip(x):
    # The input is a nonzero rational integer. Never factor the cofactor.
    assert x and x.denominator() == 1
    x = abs(x)
    for p in primes:
        x /= P(p) ** x.valuation(p)
    return int(x)


def unit(x):
    assert strip(x.numerator()) == strip(x.denominator()) == 1


def outside(g):
    # Integrality and primitivity outside every prime above S.
    for x in g:
        assert strip(denom(x)) == 1
    unit(nf.idealnorm(reduce(nf.idealadd, g)))


def check_model():
    assert strip(denom(D)) == 1
    unit(D.norm())
    for g in gs:
        u, v, middle, m, t = g
        assert u
        assert 12 * u * t - 3 * v * m + middle * middle == invariant_I
        assert (
            72 * u * middle * t
            - 27 * u * m * m
            - 27 * v * v * t
            + 9 * v * middle * m
            - 2 * middle**3
            == J
        )
        outside(g)
    print(
        "Verified quartic invariants, discriminant support and primitivity outside S."
    )


def eval2(g, pt):
    x, z = pt
    return sum(c * x ** (len(g) - 1 - i) * z**i for i, c in enumerate(g))


# Columns of the change of basis to 1,r,s,rs in the integral basis.
to_radicals = P.Mat([nf.nfalgtobasis(x) for x in (P(1), r, s, r * s)]) ** (-1)
embeddings = [(-1, -1), (1, 1), (1, -1), (-1, 1)]


def sign(t):
    return 1 if t > 0 else -1 if t < 0 else 0


def quadratic_sign(u, v):
    # Sign of u+v sqrt(e), exact by a comparison of rational squares.
    if not u:
        return sign(v)
    if not v or sign(u) == sign(v):
        return sign(u)
    return sign(u) * sign(u * u - e * v * v)


def real_sign(value, embedding):
    # Sign of U+V sqrt(f) in the selected embedding, U,V in Q(sqrt(e)).
    er, es = embedding
    x, y, z, t = to_radicals * nf.nfalgtobasis(value)
    y *= er
    z *= es
    t *= er * es
    su = quadratic_sign(x, y)
    sv = quadratic_sign(z, t)
    if not su:
        return sv
    if not sv or su == sv:
        return su
    return su * quadratic_sign(
        x * x + e * y * y - f * (z * z + e * t * t), 2 * (x * y - f * z * t)
    )


def real_value(form, point, em):
    """Sign at a real projective point possibly using one extra radical."""
    x, z, disc = point
    value = eval2(form, (x, z))
    if disc is None:
        return real_sign(value, em)
    rem = value % (W**2 - disc)
    u, v = rem.polcoef(0), rem.polcoef(1)
    su, sv = real_sign(u, em), real_sign(v, em)
    if not su:
        return sv
    if not sv or su == sv:
        return su
    return su * real_sign(u * u - disc * v * v, em)


def real_points():
    out = []
    for em in embeddings:
        pts = []
        for g in gs:
            u, v, middle, _, _ = g
            if real_sign(u, em) > 0:
                point = (1, 0, None)
            else:
                disc = 3 * v * v - 8 * u * middle
                assert real_sign(disc, em) > 0
                point = next(
                    pt
                    for pt in ((-v - W, 4 * u, disc), (-v + W, 4 * u, disc))
                    if real_value(g, pt, em) > 0
                )
            assert real_value(g, point, em) > 0
            pts.append(point)
        out.append((em, pts))
    print("Real places: 12 strictly positive values certified by exact signs.")
    return out


# Fisher's algebra L = K[W]/(W^3 - 3 I W + J). Compute all coefficients
# as remainders of polynomials, independently of any chosen root of W.
cubic = W**3 - 3 * invariant_I * W + J
quadratic = W**2 - a * W + (a * a - 9 * delta) / 4
assert cubic == (W + a) * quadratic


def square_root(x):
    if not x:
        return x
    values = nf.nfroots(W**2 - x)
    if not values:
        return None
    y = values[0]
    assert y * y == x
    # Fix the sign independently of the order returned by PARI.
    lead = next(y.lift().polcoef(i) for i in range(4) if y.lift().polcoef(i))
    return y if lead > 0 else -y


def roots(z):
    """Four square roots of z in K x K(sqrt(delta)), by CRT."""
    x = z.subst(W, -a)
    residual = z % quadratic
    # W=(a+3 sqrt(delta))/2 in the quadratic algebra.
    u = residual.polcoef(0) + a * residual.polcoef(1) / 2
    v = 3 * residual.polcoef(1) / 2
    h = square_root(x)
    n = square_root(u * u - delta * v * v)
    assert h and n
    for norm in (n, -n):
        L = square_root((u + norm) / 2)
        if L:
            m = v / (2 * L)
            assert L * L + delta * m * m == u and 2 * L * m == v
            break
    else:
        raise ValueError("No compatible square root on the quadratic factor")
    # The component signs (h,L) for tags 0,1,2,3 are ++, --, -+, +-.
    y = L + m * (2 * W - a) / 3
    for t in (h, -h):
        root = y + quadratic * (t - y.subst(W, -a)) / quadratic.subst(W, -a)
        assert not (root**2 - z) % cubic
        yield root
        yield -root


def covariants(g):
    u, v, middle, m, t = g
    h = [
        3 * v * v - 8 * u * middle,
        4 * (v * middle - 6 * u * m),
        2 * (2 * middle**2 - 24 * u * t - 3 * v * m),
        4 * (middle * m - 6 * v * t),
        3 * m * m - 8 * middle * t,
    ]
    G = [(4 * W * x + k) / 3 for x, k in zip(g, h)]
    H = [G[0], G[1] / 2, G[2] / 6 + 2 * (invariant_I - W**2) / 9]
    for j in range(5):
        val = sum(H[i] * H[j - i] for i in range(3) if 0 <= j - i < 3)
        assert not (val - G[0] * G[j]) % cubic
    return G[0], H


def gamma_forms():
    assert square_root(delta) is None
    z, H = zip(*(covariants(g) for g in gs))
    xyz = z[0] * z[1] * z[2]
    all_roots = list(roots(xyz))
    assert len(all_roots) == 4 and all(
        all_roots[i] != all_roots[j] for i in range(4) for j in range(i)
    )
    for i in range(3):
        j, k = [v for v in range(3) if v != i]
        for tag, root in enumerate(all_roots):
            ratio = (z[j] * z[k] * P.Mod(root, cubic) ** (-1)).lift()
            assert not (ratio * root - z[j] * z[k]) % cubic
            gamma = [((ratio * h) % cubic).polcoef(2) for h in H[i]]
            assert (
                gamma[1] ** 2 - 4 * gamma[0] * gamma[2]
                == rat("64/81") * gs[j][0] * gs[k][0]
            )
            outside(gamma)
            yield i, tag, gamma


def jacobi(a, n):
    assert n > 0 and n % 2 == 1 and gcd(a, n) == 1
    a %= n
    eps = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                eps = -eps
        a, n = n, a
        if n % 4 == 3 and a % 4 == 3:
            eps = -eps
        a %= n
    assert n == 1
    return eps


def exceptional(alpha, beta):
    """Product at primes outside S where the leading alpha is not a unit.

    For J the outside part of (alpha), verify O_K/J = Z/N by HNF.
    The quadratic form gamma has discriminant divisible by alpha, so at
    every such prime it is beta times a square modulo that prime. Hasse's
    bound permits a point avoiding this square's zero. The local symbols
    therefore multiply to (beta mod J / N) as a Jacobi symbol.
    """
    t = denom(alpha) * alpha
    N = strip(t.norm())
    # Adding (N) retains exactly the valuations away from S.
    ideal = nf.idealadd(t, N)
    assert N > 0 and N % 2 and nf.idealnorm(ideal) == N and ideal[0, 0] == N
    assert all(ideal[i, j] == int(i == j) for i in range(1, 4) for j in range(4))
    den = denom(beta)
    assert gcd(int(den), N) == 1
    coords = nf.nfalgtobasis(den * beta)
    v = coords[0] - sum(ideal[0, j] * coords[j] for j in range(1, 4))
    v = int(v) * pow(int(den), -1, N) % N
    assert gcd(v, N) == 1 and nf.idealadd(ideal, den * (beta - v)) == ideal
    eps = jacobi(v, N)
    assert eps == P(v).kronecker(N)
    return N.bit_length(), eps


class Place:
    """Square classes and Hilbert symbols at one finite place."""

    def __init__(self, p, prime):
        self.p = p
        self.pr = prime
        if p == 2:
            # 2 splits completely, so each completion is Q_2.
            assert len(places[p]) == 4 and prime[2] == prime[3] == 1
            self.pi = P(2)
        else:
            self.pi = nf.nfbasistoalg(prime[1])
            self.res = nf.nfmodprinit(prime)
        assert nf.nfeltval(self.pi, prime) == 1
        self.norm = int(p ** prime[3])

    def code(self, x):
        assert x
        n = int(nf.nfeltval(x, self.pr))
        u = x / self.pi**n if n else x
        if self.p == 2:
            j = next(
                j for j in (1, 3, 5, 7) if u == j or nf.nfeltval(u - j, self.pr) >= 3
            )
            return n % 2, j
        ls = int(not nf.nfmodpr(u, self.res).issquare())
        return n % 2, ls

    def square(self, x):
        return self.code(x) == (0, int(self.p == 2))

    def hilbert(self, x, y):
        m, u = self.code(x)
        n, v = self.code(y)
        if self.p == 2:
            k = (
                ((u - 1) // 2) * ((v - 1) // 2)
                + m * ((v * v - 1) // 8)
                + n * ((u * u - 1) // 8)
            )
        else:
            k = m * n * ((self.norm - 1) // 2) + m * v + n * u
        answer = (-1) ** k
        if self.p == 2:
            # A rational representative of the unit modulo 8 suffices.
            assert answer == P(u << m).hilbert(v << n, 2)
        else:
            assert answer == nf.nfhilbert(x, y, self.pr)
        return answer


def local_points():
    """Match the witnesses to prime ideals without requiring a Sage ordering."""
    expected = [(p, i) for p in primes for i in range(len(places[p]))]
    data = {}
    for g, rows in zip(gs, raw):
        assert sorted((p, i) for p, i, _ in rows) == expected
        for p, i, pt in rows:
            point = tuple(map(elem, pt))
            val = eval2(g, point)
            assert any(point) and val
            data.setdefault((p, i), []).append((point, val))
    out = []
    for p in primes:
        locs = [Place(p, pr) for pr in places[p]]
        indices = range(len(locs))
        ok = [
            [all(loc.square(t) for _, t in data[p, i]) for i in indices] for loc in locs
        ]
        order = next(
            perm
            for perm in permutations(indices)
            if all(ok[i][j] for i, j in enumerate(perm))
        )
        for loc, j in zip(locs, order):
            out.append((loc, [pt for pt, _ in data[p, j]]))
    assert len(out) == 159
    print(
        "Finite places:",
        len(primes),
        "rational primes,",
        len(out),
        "places, 477 nonzero square values.",
    )
    return out


def run():
    check_model()
    real = real_points()
    local = local_points()
    labels = ("g0", "g1", "k3")
    count = 0
    print(
        "input, second, root, finite negatives, real negatives, outside bits, Jacobi, total"
    )
    for first, tag, gamma in gamma_forms():
        for second in range(3):
            if first == second:
                continue
            alpha = gs[second][0]
            vals = [loc.hilbert(alpha, eval2(gamma, pts[first])) for loc, pts in local]
            signs = []
            for em, pts in real:
                t = real_value(gamma, pts[first], em)
                sgn = real_sign(alpha, em)
                assert t and sgn
                signs.append(-1 if t < 0 and sgn < 0 else 1)
            bits, eps = exceptional(alpha, gamma[0])
            total = eps * (-1) ** (vals.count(-1) + signs.count(-1))
            print(
                labels[first],
                labels[second],
                tag,
                vals.count(-1),
                signs.count(-1),
                bits,
                eps,
                total,
                flush=True,
            )
            assert total == -1
            count += 1
    assert count == 24
    print("All 24 evaluations of the same pairing equal -1.")


if __name__ == "__main__":
    run()
