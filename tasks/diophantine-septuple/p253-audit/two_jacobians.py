"""Measure the p-adic first variations and force an extra digit by auxiliary reductions."""

from pathlib import Path
from math import gcd, isqrt, prod
from fractions import Fraction as Q
import json
import arithmetic as h
from split_rank import model, choose, factors
from rank_screen import norm, sqrt, primes
from quintic_scan import logc, group_order


def initialize(sid, index):
    global T, S, U, V, L, W, R, D0, D1, J, jx, X, disc
    T = tuple(
        map(
            Q,
            next(r["entries"] for r in json.load(open("rows.json")) if r["id"] == sid),
        )
    )
    S = [T[int(j) - 1] for j in index]
    X = next(t for t in T if t not in S)
    R, U, V, shift = model(S)
    assert not shift
    L = sqrt(prod(U - r for r in R))
    W = U + V * X
    h.f = h.coeffs(R)
    disc = h.disc = 256 * prod((u - v) ** 2 for u, v in choose(R, 2))
    raw = json.loads(Path("alt/" + sid + "-" + index + ".forms").read_text())
    h.delta = {i: h.decode(d) for i, d in enumerate(raw["delta"])}
    h.B = {
        (i, j): h.decode(raw["B"][str(min(i, j)) + str(max(i, j))])
        for i in range(4)
        for j in range(4)
    }
    D0 = (U, L)
    D1 = (W, sqrt(prod(W - r for r in R)))
    J = [h.theta(U), h.theta(W), h.pair(D0, D1), h.pair(D0, (W, -D1[1]))]
    jx = lambda x: h.theta(U + V * x)
    assert all(u.denominator == 1 for u in [U, L])
    assert all(h.dup(h.theta(w))[0] == 4 * prod(w - r for r in R) for w in range(9))


def group(p):
    assert (
        p in primes(p + 1)
        and disc % p
        and all((t.numerator * t.denominator) % p for t in T)
    )
    assert norm(V, p) * norm(L, p) and len({norm(t, p) for t in T}) == 6
    t = [norm(a, p) for a in S]
    rs = [-pow(x, -1, p) % p for x in t]
    squares = {z * z % p for z in range(p)}
    n = (
        1
        + 5
        + 2 * sum(prod(1 + a * x for a in t) % p in squares - {0} for x in range(p))
    )
    return group_order(rs, p, n)


def allowed(p):
    t = [norm(a, p) for a in T]
    a = {x * x % p for x in range(p)}
    return [x for x in range(p) if all((1 + x * v) % p in a for v in t)] + (
        [None] if len({v in a for v in t}) == 1 else []
    )


def mu(v, q):
    z = h.primitive(v)
    return h.exact(h.dup, z, q)[0] if gcd(q, *h.dup(z)) > 1 else Q(0)


def measure(p):
    N = group(p)
    assert N % p and norm(D1[1], p)
    m = p * p
    a, b = logc(S, 0, p, N)
    c, d = logc(S, X, p, N)
    inv = pow((a * d - b * c) * N, -1, p)
    r = d * inv * N**2 % p
    s = -b * inv * N**2 % p
    assert ((a * r + c * s) % p, (b * r + d * s) % p) == (N % p, 0)

    def ll(v):
        z = norm(v, m)
        assert z % p
        return ((1 - pow(z, p - 1, m)) // p) % p

    def loc(v):
        Z = h.mult(v, N, m)
        assert not any(Z[:-1])
        return ll(Z[-1]) * pow(N, -2, p) % p

    def hh(v):
        z = h.primitive(v)
        return (loc(z) - sum(norm(mu(z, q), p) * ll(q) for q in factors(disc))) % p

    H = [hh(v) for v in J]
    h0, h1, hp, hm = H
    assert (hp + hm - 2 * h0 - 2 * h1) % p == 0
    jl = (loc(jx(p)) - loc(jx(0))) % p
    assert (loc(jx(-p)) - loc(jx(0)) + jl) % p == 0
    jg = (2 * r * h0 + s * (hp - h0 - h1)) % p
    quadratic = (r * r * h0 + r * s * (hp - h0 - h1) + s * s * h1) % p
    return (r, s), jg, jl, (jg - jl) % p, quadratic


def normal(v, q):
    v = [norm(t, q) for t in v]
    u = next(t for t in v if t)
    return tuple(t * pow(u, -1, q) % q for t in v)


def add(a, b, d, q):
    k = next(i for i, t in enumerate(d) if t)
    B = h.biq(a, b)
    c = B[k][k] * pow(d[k], -1, q) % q
    return normal([(2 * B[k][i] - c * d[i]) % q for i in range(4)], q)


def sieve(p, q, pair, tvals, restrict=None):
    N = group(q)
    assert N % p == 0 and q != p
    n = N // p

    def project(v):
        return normal(h.mult(v, n, q), q)

    A, B, C, D = map(project, J)
    candidates = allowed(q) if restrict is None else restrict
    images = {project(jx(x)) if x != None else h.O for x in candidates}
    assert A in images
    # h.mult works with local unit coordinates. All marked denominators must be units here.
    r, s = pair

    # Start with A, B and their known difference. Obtain A+t(rA+sB) by a grid recurrence.
    def seq(first, second, inc):
        z = [first, second]
        for _ in range(2, p + 1):
            z.append(add(z[-1], inc, z[-2], q))
        assert z[-1] == z[0]
        return z

    row0 = seq(h.O, A, A)
    row1 = seq(B, C, A)
    assert row1[p - 1] == D

    def combo(i, j):
        i = i % p
        return seq(row0[i], row1[i], B)[j % p]

    H = combo(r, s)
    line = seq(A, combo(1 + r, s), H)
    new = {t for t in tvals if line[t] in images}
    assert 0 in new
    return new
