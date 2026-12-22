"""Lower bounds from marked rational points reduced at pairs of small primes."""

from math import prod, isqrt
from fractions import Fraction as Q
from itertools import combinations
from collections import Counter
import json


def primes(stop):
    return [
        p for p in range(5, stop, 2) if all(p % j for j in range(3, isqrt(p) + 1, 2))
    ]


def sqrt(a):
    s = Q(isqrt(a.numerator), isqrt(a.denominator))
    assert s * s == a
    return s


def norm(x, q):
    return x.numerator * pow(x.denominator, -1, q) % q


def cubic(T, I):
    S = [T[j] for j in I]
    shift = S.pop() if len(I) == 4 else 0
    a = [s - shift for s in S]
    L = prod(a)
    rs = [-L / b for b in a]
    points = []
    for z in [0] + [v for v in T if v not in [T[j] for j in I]]:
        if 1 + shift * z == 0:
            continue
        x = L * z / (1 + shift * z)
        y = sqrt(prod(x - r for r in rs))
        points.append((x, y))
    return rs, points


def add(X, Y, A, B, q):
    if X is None:
        return Y
    if Y is None:
        return X
    x, y = X
    u, v = Y
    if x == u and (y != v or not y):
        return None
    a, b = (3 * x * x + 2 * A * x + B, 2 * y) if u == x else (v - y, u - x)
    h = a * pow(b, -1, q) % q
    z = (h * h - A - x - u) % q
    return z, (h * (x - z) - y) % q


def rows(rs, pts, q, l, N):
    A = -sum(rs) % q
    B = sum(a * b for a, b in combinations(rs, 2)) % q

    def plus(x, y):
        return add(x, y, A, B, q)

    T = []
    for pt in pts:
        z = None
        for b in bin(N // l)[2:]:
            z = plus(z, z)
            if b == "1":
                z = plus(z, pt)
        T.append(z)
    g = next((x for x in T if x), None)
    if g is None:
        return None
    w = None
    L = []
    for i in range(l):
        L.append(w)
        w = plus(w, g)
    assert w is None and len(set(L)) == l
    return [L.index(x) for x in T]


def certificate(T, I, qs):
    r, X = cubic(T, I)
    witnesses = {}
    excl = {}
    for p in qs:
        if any(t.denominator % p == 0 for t in r + [a for pt in X for a in pt]):
            continue
        rs = [norm(t, p) for t in r]
        if len(set(rs)) < 3:
            continue
        chi = chars[p]
        N = (
            p
            + 1
            + sum(chi[(x - rs[0]) * (x - rs[1]) * (x - rs[2]) % p] for x in range(p))
        )
        for l in [3, 5, 7, 11, 13, 17]:
            if p == l:
                continue
            if N % l:
                excl.setdefault(l, p)
                continue
            if N % (l * l) == 0:
                continue
            vs = rows(rs, [(norm(x, p), norm(y, p)) for x, y in X], p, l, N)
            if not vs:
                continue
            old = witnesses.setdefault(l, [])
            if not old:
                old.append((p, N, vs))
            elif len(old) == 1:
                us = old[0][2]
                if any(
                    (vs[i] * us[j] - vs[j] * us[i]) % l
                    for i, j in combinations(range(len(us)), 2)
                ):
                    old.append((p, N, vs))
        for l, v in witnesses.items():
            if len(v) > 1 and l in excl:
                return [l, excl[l], v]
    return None


def scan(f, limit):
    global chars
    qs = primes(limit)
    chars = {
        p: [0] + [1 if pow(x, (p - 1) // 2, p) == 1 else -1 for x in range(1, p)]
        for p in qs
    }
    blocked = []
    counts = Counter()
    for a in f:
        s = a["id"]
        if a["ct_status"] == "RANK_ONE":
            continue
        T = tuple(map(Q, a["entries"]))
        for n in (3, 4):
            for I in combinations(range(6), n):
                i = "".join(str(j + 1) for j in I)
                c = certificate(T, I, qs)
                if not c:
                    blocked.append([s, i])
                else:
                    counts[n] += 1
                print(json.dumps([s, i, c], separators=(",", ":")), flush=True)
    import sys

    print(
        "lower bound two",
        counts,
        "unproved",
        len(blocked),
        blocked[:24],
        file=sys.stderr,
    )


if __name__ == "__main__":
    assert __debug__
    scan(json.load(open("rows.json")), 360)
