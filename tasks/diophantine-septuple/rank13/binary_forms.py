"""Audit of Fisher's binary quartic formula using PARI and exact field arithmetic."""

from collections import defaultdict
from certificate import (
    HERE,
    P,
    F,
    nf,
    candidates,
    ledger,
    primes,
    places,
    support,
    models,
    rat,
    elem,
    rowspace,
    local_code,
    integral_outside_S,
    unit_outside_S,
    factor,
    add,
)
import json
from math import gcd
from itertools import permutations
from functools import reduce
from operator import xor

R = HERE / "data"


def denom(x):
    d = P(1)
    for c in nf.nfalgtobasis(x):
        d = d.lcm(c.denominator())
    return d


def load(name):
    return json.loads((R / (name + ".json")).read_text())


def square_root(t):
    if not t:
        return t
    roots = nf.nfroots(W * W - t)
    if not roots:
        return None
    r = roots[0]
    assert r * r == t
    return r


W = P.varhigher("t")
a, b, q, gm = models[0]
invariant_I = a * a - 3 * b
J = -2 * a**3 + 9 * a * b
D = 4 * invariant_I**3 - J * J
assert D == 27 * b * b * (a * a - 4 * b)
unit_outside_S(D)
gs = [list(map(elem, load(f"g{i}" if i < 3 else f"k{i}"))) for i in range(6)]


def outside(g):
    for x in g:
        integral_outside_S(x)
    ideal = reduce(nf.idealadd, g)
    factor(nf.idealnorm(ideal), primes)


for g in gs:
    u, v, middle, m, t = g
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

# Direct polynomial arithmetic in K[W]/(W^3-3IW+J).
cubic = W**3 - 3 * invariant_I * W + J


def inv(g):
    u, v, middle, m, t = g
    return (4 * u * W + 3 * v * v - 8 * u * middle) / 3


def key(g):
    return inv(g).subst(W, -a)


def simple_root(z):
    x = z.subst(W, -a)
    # Write z at W=(a + 3*gm*sqrt(q))/2 as middle+m*sqrt(q).
    d = (a * a - 9 * q * gm**2) / 4
    rem = z % (W * W - a * W + d)
    middle = rem.polcoef(0) + a * rem.polcoef(1) / 2
    m = 3 * gm * rem.polcoef(1) / 2
    assert x and middle * middle - q * m * m
    h = square_root(x)
    n = square_root(middle * middle - q * m * m)
    assert h and n
    for v in (n, -n):
        L = square_root((middle + v) / 2)
        if L:
            M = m / (2 * L)
            assert L * L + q * M * M == middle and 2 * L * M == m
            break
    else:
        raise ValueError("no square root over quadratic component")
    y0 = L + M * (2 * W - a) / (3 * gm)
    Z = W * W - a * W + d

    def unpack(x):
        y = y0 + Z * (x - y0.subst(W, -a)) / Z.subst(W, -a)
        assert not (y * y - z) % cubic
        return y

    return unpack(h), unpack(-h)


def H(g):
    u, v, middle, m, t = g
    Hess = [
        3 * v * v - 8 * u * middle,
        4 * (v * middle - 6 * u * m),
        2 * (2 * middle * middle - 24 * u * t - 3 * v * m),
        4 * (middle * m - 6 * v * t),
        3 * m * m - 8 * middle * t,
    ]
    G = [(4 * W * x + h) / 3 for x, h in zip(g, Hess)]
    H = [G[0], G[1] / 2, G[2] / 6 + 2 * (invariant_I - W**2) / 9]
    for j in range(5):
        h = sum(H[k] * H[j - k] for k in range(3) if 0 <= j - k < 3)
        assert not (h - G[0] * G[j]) % cubic
    return H


def Gam(i, j, k):
    z = inv(gs[i]) * inv(gs[j]) * inv(gs[k])
    for m in simple_root(z):
        rel = (inv(gs[j]) * inv(gs[k]) * P.Mod(m, cubic) ** (-1)).lift()
        Gam = [((rel * Hj) % cubic).polcoef(2) for Hj in H(gs[i])]
        assert Gam[1] ** 2 - 4 * Gam[0] * Gam[2] == rat("64/81") * gs[j][0] * gs[k][0]
        outside(Gam)
        yield Gam


def rowbits(arr):
    return sum(int(z) << j for j, z in enumerate(arr))


def accum(ledger, ncols):
    return [
        reduce(xor, (rowbits(row[3][i][:ncols]) for row in ledger))
        for i in range(len(ledger[0][3]))
    ]


def mask(v):
    return sum(1 << j for j, (_, pr) in enumerate(places) if nf.nfeltval(v, pr) % 2)


def selection():
    basis = {}
    cs = candidates[0]

    def reduce_mask(t, z):
        for k in sorted(basis, reverse=True):
            if (t >> k) & 1:
                u, v = basis[k]
                t ^= u
                z ^= v
        return t, z

    for i, x in enumerate(cs):
        t, z = reduce_mask(mask(x), 1 << i)
        assert t
        basis[t.bit_length() - 1] = t, z
    known = [b]
    r = elem(["-4/75", "-24/275", "-8/825", "4/825"])
    s = elem(["-27/14", "-18/55", "9/55", "18/385"])
    T = (F(0), F(53460))
    S = (F(1296), F(15876))
    U = add(T, add(T, T))
    U = add(U, U)
    u = add(S, add(T, add(U, U)))[0] / 1485
    g = (u + F(27, 20)) / (u - F(5, 9))
    G, H = g.numerator, g.denominator
    known.append(7 * (1 - s) ** 2 * (r * r * H - G))
    first = accum(ledger[0]["places"], 27)
    second = accum(load("out2"), 27)
    print(
        "ranks",
        len(rowspace(first)),
        len(rowspace(second)),
        len(rowspace(first + second)),
    )
    assert (
        len(rowspace(first)) == 4
        and len(rowspace(second)) == 20
        and len(rowspace(first + second)) == 22
    )
    classes = []
    for i, v in enumerate(known + [key(g) for g in gs]):
        rem, code = reduce_mask(mask(v), 0)
        assert not rem
        y = v
        for j, c in enumerate(cs):
            if code >> j & 1:
                y /= c
        assert square_root(y)
        assert all((code & t).bit_count() % 2 == 0 for t in first + second)
        classes.append(code)
        print("projection", i, "coeff mask", code, "rank", len(rowspace(classes)))
    assert len(rowspace(classes[:5])) == 5
    assert classes[5:] == [
        classes[2] ^ classes[3],
        classes[2] ^ classes[4],
        classes[3] ^ classes[4],
    ]


def verify_left():
    T = (F(0), F(53460))
    S = (F(1296), F(15876))
    U = add(T, add(T, T))
    U = add(U, U)
    U = add(T, add(U, U))
    g = (add(U, S)[0] / 1485 + F(27, 20)) / (add(U, S)[0] / 1485 - F(5, 9))
    G, H = g.numerator, g.denominator
    r = elem(["-4/75", "-24/275", "-8/825", "4/825"])
    s = elem(["-27/14", "-18/55", "9/55", "18/385"])
    c = 7 * (1 - r) * (1 - s)
    L = r * r * H - G
    assert a == -2 * c * (H * r * s - G) and b == c * c * L * (s * s * H - G)
    x0 = c * L * (1 - s) / (1 - r)
    y0 = square_root(x0 * (x0 * x0 + a * x0 + b))
    assert y0
    delta = a * a - 4 * b
    xs = [delta]
    for u in [U[0] / 1485, add(U, (S[0], -S[1]))[0] / 1485]:
        vv = rat((1 - F(27, 20) * u) / (1 + F(5, 9) * u))
        for v in [square_root(vv), -square_root(vv)]:
            if not square_root((v - r) * (v - s) / ((1 - r) * (1 - s))):
                continue
            x = c * L * (v - s) / (v - r)
            y = square_root(x * (x * x + a * x + b))
            assert y
            slope = (y - y0) / (x - x0)
            X = slope * slope - a - x - x0
            Y = slope * (x - X) - y
            assert X and X * (X * X + a * X + b) == Y * Y
            XX = 2 * X + a + 2 * Y / square_root(X)
            YY = 2 * square_root(X) * XX
            assert XX and YY * YY == XX * (XX * XX - 2 * a * XX + delta)
            xs.append(XX)
            break
    assert len(xs) == 3
    cs = candidates[1]
    piv = {}

    def red(t, k=0):
        for j in sorted(piv, reverse=True):
            if t >> j & 1:
                u, v = piv[j]
                t ^= u
                k ^= v
        return t, k

    for i, d in enumerate(cs):
        u, v = red(mask(d), 1 << i)
        assert u
        piv[u.bit_length() - 1] = u, v
    first = accum(ledger[0]["places"], 27)
    second = accum(load("out2"), 27)
    known = []
    for x in xs:
        u, k = red(mask(x))
        assert not u
        row = 0
        for j, cj in enumerate(cs):
            if k >> j & 1:
                x /= cj
                row ^= second[j]
        assert square_root(x)
        assert len(rowspace(first + [row])) == len(rowspace(first))
        known.append(k)
    print("left kernel classes", known, "rank", len(rowspace(known)))
    assert len(rowspace(known)) == 2


def eval2(g, pt):
    x, z = pt
    return sum(c * x ** (len(g) - 1 - i) * z**i for i, c in enumerate(g))


def find_matches():
    loc = defaultdict(dict)
    for i, g in enumerate(gs):
        rows = load(f"loc{i}")
        assert len(rows) == len(places)
        assert sorted((p, k) for p, k, pt in rows) == [
            (p, k) for p in primes for k in range(len(nf.idealprimedec(p)))
        ]
        for p, k, pt in rows:
            point = tuple(map(elem, pt))
            val = eval2(g, point)
            assert any(point) and val
            loc[p].setdefault(k, []).append((point, val))
    result = []
    ambiguities = 0
    for p, rows in loc.items():
        Pset = list(nf.idealprimedec(p))
        acceptable = []
        for pr in Pset:
            code = local_code(p, pr)
            acceptable.append(
                [
                    all(code(v) == 0 for _, v in coords)
                    for k, coords in sorted(rows.items())
                ]
            )
        good = [
            perm
            for perm in permutations(range(len(Pset)))
            if all(acceptable[i][j] for i, j in enumerate(perm))
        ]
        assert good, p
        ambiguities += len(good) > 1
        for pr, ix in zip(Pset, good[0]):
            result.append((p, pr, [pt for pt, v in rows[ix]]))
    assert len(result) == 147
    print(
        "local points checked:", len(result) * 6, "ambiguous permutations", ambiguities
    )
    return result


def jac(a, n):
    assert n > 0 and n % 2 == 1 and gcd(a, n) == 1
    a %= n
    eps = 1
    while a:
        while not a & 1:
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
    # Remove *only* primes of S; no factorization of the remaining integer.
    den = denom(alpha)
    n = abs((den * alpha).norm())
    assert n.denominator() == 1
    for p in primes:
        n /= P(p) ** n.valuation(p)
    N = int(n)
    assert N > 0 and N % 2 and all(N % p for p in primes)
    # J=(den*alpha,N) is the S-free part of (alpha).
    Y = nf.idealadd(den * alpha, N)
    assert nf.idealnorm(Y) == N and Y[0, 0] == N
    assert all(Y[i, j] == int(i == j) for i in range(1, 4) for j in range(4))
    den = denom(beta)
    assert gcd(int(den), N) == 1
    coords = nf.nfalgtobasis(den * beta)
    v = coords[0] - sum(Y[0, j] * coords[j] for j in range(1, 4))
    v = int(v) * pow(int(den), -1, N) % N
    assert gcd(v, N) == 1 and nf.idealadd(Y, den * (beta - v)) == Y
    eps = jac(v, N)
    assert eps == P(v).kronecker(N)
    missing = [p for p in support if p not in primes and N % p == 0]
    assert not missing
    return N.bit_length(), eps, missing


def run():
    local = find_matches()
    count = 0
    for i, j, k in [(0, 1, 3), (0, 2, 4), (1, 2, 5)]:
        for i, j in ((i, j), (j, i)):
            for idx, gamma in enumerate(
                (v for t in Gam(i, j, k) for v in (t, [-h for h in t]))
            ):
                for ell in (j, k):
                    alpha = gs[ell][0]
                    vals = []
                    for p, pr, pts in local:
                        beta = eval2(gamma, pts[i])
                        assert beta
                        e = int(nf.nfhilbert(alpha, beta, pr))
                        assert e in (-1, 1)
                        vals.append(e)
                    n, eps, missing = exceptional(alpha, gamma[0])
                    total = (-1) ** vals.count(-1) * eps
                    print(
                        "test",
                        i,
                        j,
                        k,
                        "root",
                        idx,
                        "lead",
                        ell,
                        "local minus",
                        vals.count(-1),
                        "outside",
                        n,
                        eps,
                        missing,
                        "total",
                        total,
                        flush=True,
                    )
                    assert total == 1
                    count += 1
    assert count == 48


if __name__ == "__main__":
    selection()
    verify_left()
    run()
