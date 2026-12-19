"""Reproduce the two fixed height comparisons. V13 still requires the rank hypothesis.

The ladder, homogeneous polynomials and integer operations are shared with
quadratic3457. Run this script as a separate process with the supplied inputs.
"""

import json
import math
import sys
from itertools import combinations
from pathlib import Path

from arithmetic import (
    ROOT,
    F,
    P,
    anchors,
    dE,
    disk,
    mul,
    outer,
    point,
    prime,
    projective,
    red,
    sqrtq,
)
from cantor import logarithms
from descent import dimension

# isort: split
# arithmetic installs the sibling quadratic3457 directory first.
import check_flynn
import kummer as km
from corrections import ep, sequence
from data import val, valuation
from height import ex, mult


def model(h):
    j = 1 if h == 13 else 0
    v = outer(h)
    a, b, c = anchors
    t = [v[1 - j], a, b, v[2], c, v[j]]
    packet = json.loads((ROOT / "packets" / f"{h}-{j}.json").read_text())
    perm = [0, 1, 2, 4, 3] if h == 13 else [2, 0, 1, 4, 3]
    roots = [packet["roots"][i] for i in perm]
    row = (ROOT / f"v{h}/V{h}.csv").read_text().strip()
    assert row == f"V{h}," + " ".join(map(str, t))
    assert len(set(t)) == 6 and all(t)
    for i, k in combinations(t, 2):
        assert sqrtq(1 + i * k) > 0
    dim, primes = dimension(roots, packet["selmer"])
    assert (dim, len(primes)) == ((8, 134) if h == 13 else (6, 176))
    V = (roots[1] - roots[0]) / (1 / t[0] - 1 / t[1])
    U = roots[0] + V / t[0]
    L = sqrtq(V**5 / math.prod(t[:5]))
    assert [U - V / u for u in t[:5]] == roots
    assert all(x.denominator == 1 for x in (U, V, L))
    return t, roots, primes, int(U), int(V), int(L), packet


def lift_index(h, path):
    # The preceding uniform sieve gives both the 420 and 34860 congruences.
    M = 34860 if h == 13 else 420
    rows = json.loads((path / "sieve.json").read_text())
    for q, tests in rows:
        assert prime(q)
        surviving = set(range(1, q))
        for ell, r in tests:
            assert M * q % r == 0
            orbit, edge = projective(ell, r)
            assert all(edge(orbit[1 % r][0], z) for z in orbit[h % r])
            surviving = {
                i
                for i in surviving
                if all(edge(orbit[(1 + i * M) % r][0], z) for z in orbit[h % r])
            }
        assert not surviving
        M *= q
    print("M, extra rows and tests", M, len(rows), sum(len(ts) for _, ts in rows))
    assert M == {13: 3079521244800, 15: 2634289257600}[h]
    return M


def disks(h, q, M, path, t, w, primes, U, V, L):
    periods = {
        int(k): v for k, v in json.loads((path / "periods.json").read_text()).items()
    }
    assert M % (3 * math.lcm(h - 1, h + 1)) == 0
    assert q not in primes and (V * L * dE) % q
    for z in (1485, abs(V), dE):
        assert math.prod(p ** valuation(z, p) for p in primes) == z
    strict = {}
    boundary = []
    simple = []
    used = set()
    f = km.f
    for p in sorted(primes + [q]):
        pairs = [(i, k) for i, k in combinations(range(5), 2) if (w[i] - w[k]) % p == 0]
        if p > 13 and V % p and len(pairs) == 1:
            i, k = pairs[0]
            assert val(t[i], p) == val(t[k], p) == 0 and val(t[i] - t[k], p) == 1
            assert dE % p and (U - w[i]) % p and 1485 % p
            assert (L % p != 0) or (h, p) == (13, 157)
            simple.append(p)
            continue
        if p < 13:
            r = {2: 3, 3: 12, 5: 2, 7: 6, 11: 4}[p]
            x, y = mul(r, P)
            s = val(-x / y, p)
            assert s >= 1 and (val(x, p), val(y, p)) == (-2 * s, -3 * s)
        else:
            assert dE % p
            r, s = periods[p], 1
            used.add(p)
            assert r > 0 and mul(r, point(P, p), p) is None
        assert M % r == 0
        e = s + valuation(M // r, p)
        b = min(
            valuation(4469256, p) + 2 * e,
            valuation(5715943200, p) + 4 * e,
            valuation(106920, p) + e,
        ) - valuation(1485, p)
        d = b + valuation(V, p) - valuation(2 * L, p)
        assert b >= 1 and min(val(a, p) + b for a in t[:5]) > 2 * val(2, p)
        if d > 0:
            strict[p] = b
            continue
        assert d == 0 and p > 13 and (val(V, p), val(L, p)) == (1, 2)
        assert sum(val(a, p) == 1 for a in t[:5]) == 1
        assert sum((a - U) % p == 0 for a in w) == 4
        R = -(f[2] + 2 * f[3] * U + 4 * f[4] * U**2 + 6 * U**3)
        assert all(
            (km.dup((1, 2 * U, U * U, R + z))[0] - 4 * z**3) % p == 0 for z in range(5)
        )
        boundary.append(p)
    assert set(periods) == used and strict[q] >= 2
    assert (len(strict), len(boundary), len(simple)) == {
        13: (9, 49, 77),
        15: (9, 50, 118),
    }[h]
    print("Strict, boundary, simple", strict, len(boundary), len(simple))


def configure(w, path, source):
    raw = json.loads((path / "forms.json").read_text())
    km.f = km.coeffs(w)
    km.delta = {i: km.decode(a) for i, a in enumerate(raw["delta"])}
    km.B = {
        (i, j): km.decode(raw["B"][str(min(i, j)) + str(max(i, j))])
        for i in range(4)
        for j in range(4)
    }
    if source:
        check_flynn.D = Path(source)
        assert check_flynn.forms(km.f) == (km.B, km.delta)
    assert km.dup(km.O) == km.O
    for x in range(9):
        v = sum(z * x**i for i, z in enumerate(km.f))
        d = sum(i * z * x ** (i - 1) for i, z in enumerate(km.f) if i)
        y = km.dup(km.theta(x))
        assert y[0] == 4 * v and y[3] == d * d - 4 * v * (
            km.f[2] + 2 * km.f[3] * x + 4 * km.f[4] * x * x + 6 * x**3
        )


def corrections(path, points, primes, w):
    disc = 256 * math.prod((a - b) ** 2 for a, b in combinations(w, 2))
    names = ["D0", "D1", "D0+D1", "D0-D1", "E"]
    table = {}
    for name, v in zip(names, points):
        ell = name == "E"
        fn = ep if ell else km.dup
        v = (0, 1) if ell else km.primitive(v)
        g = math.gcd(*fn(v))
        col = {}
        for p in primes:
            if g % p:
                continue
            g //= p ** valuation(g, p)
            d = valuation(dE if ell else disc, p)
            bound = max(2, d if ell else d * d // 3)
            k = 1
            while 3 * 4**k <= d * bound**2:
                k += 1
            es = sequence(fn, v, p, k, k * d + 1)
            assert es and all(0 < a <= d for a in es)
            lo = sum((F(a, 4**i) for i, a in enumerate(es, 1)), F(0))
            hi = lo + F(d, 3 * 4**k) if len(es) == k else lo
            z = ((lo + hi) / 2).limit_denominator(bound)
            assert lo <= z <= hi and hi - lo < F(1, bound**2)
            col[str(p)] = str(z)
        assert g == 1
        table[name] = col
    assert table == json.loads((path / "mu.json").read_text())
    return [table[name] for name in names]


def run(h, source):
    path = ROOT / f"v{h}"
    j, q = (1, 83) if h == 13 else (0, 71)
    t, w, primes, U, V, L, _ = model(h)
    print("h, omission, prime", h, j, q)
    configure(w, path, source)
    disks(h, q, lift_index(h, path), path, t, w, primes, U, V, L)
    n, v0, v1 = logarithms(h, j, q)
    ne = (
        sum(
            1 + ((a > 0) - (a == q - 1) * 2)
            for x in range(q)
            for a in [pow((x + 2673) * (x - 972) * (x - 1100), (q - 1) // 2, q)]
        )
        + 1
    )
    assert (n, ne) == {13: (5728, 84), 15: (5760, 72)}[h]
    z = sqrtq(math.prod(1 + t[5] * a for a in t[:5]))
    assert red(z, q)
    P0 = (U, L)
    P1 = (U + V * t[5], L * z)

    def theta(x):
        return km.theta(U + V * x)

    pts = [theta(0), theta(t[5]), km.pair(P0, P1), km.pair(P0, (P1[0], -P1[1])), ex(0)]
    mu = corrections(path, pts, primes, w)
    m = q * q

    def ll(x):
        assert x % q
        return (1 - pow(x, q - 1, m)) // q % q

    def loc(a):
        N = n if len(a) == 4 else ne
        b = mult(a, N, m)
        assert not any(b[:-1])
        return ll(b[-1]) * pow(N, -2, q) % q

    H = [
        (loc(km.primitive(a)) - sum(red(F(x), q) * ll(int(p)) for p, x in col.items()))
        % q
        for a, col in zip(pts, mu)
    ]
    h0, h1, hs, hm, he = H
    assert (hs + hm - 2 * h0 - 2 * h1) % q == 0
    # Match the local choice in cantor.py to the positive rational ordinate.
    a, c = v0
    sg = 1 if red(z, q) <= q // 2 else -1
    b, d = (sg * i % q for i in v1)
    Z, X = mult(ex(0), ne + 1, m)
    X = X * pow(Z, -1, m) % m
    assert X % q == 0
    e = X // q * pow(53460 * ne, -1, q) % q
    det = (a * d - b * c) % q
    A, B, C = d * pow(det, -1, q) % q, -c * pow(det, -1, q) % q, pow(36 * e, -1, q)
    gj = (2 * A * h0 + B * (hs - h0 - h1)) % q
    ge = 2 * C * he % q
    lj = (loc(theta(q)) - loc(theta(0))) % q
    le = (loc(ex(q)) - loc(ex(0))) % q
    delta = (gj - 2 * ge - lj + 2 * le) % q
    assert (a, c, b, d, e, *H, A, B, C, gj, ge, lj, le, delta) == {
        13: (1, 80, 67, 3, 39, 53, 76, 75, 17, 1, 11, 11, 71, 74, 59, 57, 27, 36),
        15: (1, 50, 15, 0, 52, 59, 28, 42, 61, 4, 0, 19, 41, 68, 44, 10, 21, 12),
    }[h]
    print("Log columns", (a, c), (b, d), e, "heights", H, "solution", (A, B, C))
    print("Global J E", gj, ge, "local J E", lj, le, "difference", delta)
    print(
        "Conditional on rank two."
        if h == 13
        else "Rank two. Nonzero solutions excluded."
    )


if __name__ == "__main__":
    disk()
    for h in (13, 15):
        run(h, sys.argv[1] if len(sys.argv) > 1 else None)
