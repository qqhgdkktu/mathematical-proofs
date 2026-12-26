"""Refine the finite sieve using first-order Abel–Jacobi logarithms.
Run after sieve.py. The independent reductions at p and q share one rational class.
"""

import json, sys, os
from fractions import Fraction as Q
from math import prod
from pathlib import Path
from itertools import product

D = Path(sys.argv[1]).resolve()
work = Path(__file__).resolve().parent
os.chdir(D)
sys.path.insert(0, str(D))
from rank_extra import a, rows
from quintic_scan import logc

cases = [("S0836", "12356"), ("S1007", "12456"), ("S3237", "12356")]


def project(S, t, p, q, N, V):
    assert q != p and not N % p and N % (p * p)
    F = a.poly(S, q)

    def proj(D):
        return a.multiple(D, N // p, F, q)

    A = proj(a.point(S, Q(0), q))
    B = proj(a.point(S, t, q))
    G = A if A != a.O else B
    if G == a.O:
        return
    g = {}
    D = a.O
    for i in range(p):
        g[a.cls(D)] = i
        D = a.add(D, G, F, q)
    assert D == a.O and len(g) == p
    sq = {i * i % q: i for i in range(q)}

    def val(u):
        if u is None:
            return 0
        y = sq[prod(1 + a.red(t, q) * u for t in S) % q]
        return g[a.cls(proj(([(-u) % q, 1], [y])))]

    return g[a.cls(A)], g[a.cls(B)], {u: val(u) for u in V}


def run(s, I):
    T = rows[s]
    S = [T[int(i) - 1] for i in I]
    t = next(t for t in T if t not in S)
    raw = json.load(open(work / (s + "-sieve.json")))
    orders = {int(q): N for q, N in raw["orders"].items()}
    U = {int(q): set(z) for q, z in raw["final"].items()}
    maps = {(p, q): (v, w, dict(d)) for p, q, v, w, d in raw["maps"]}
    domains = {p: set(product(range(p), repeat=2)) for p in set(p for p, q in maps)}
    loc = {}
    examined = set()
    added = []

    def narrow():
        count = 0
        for (p, q), (v, w, d) in maps.items():
            img = {j for z in U[q] for j in (d[z], -d[z] % p)}
            n = len(domains[p])
            domains[p] = {c for c in domains[p] if (v * c[0] + w * c[1]) % p in img}
            count += n - len(domains[p])
            assert (1, 0) in domains[p]
            img = {(v * h + w * k) % p for h, k in domains[p]}
            n = len(U[q])
            U[q] = {z for z in U[q] if d[z] in img}
            count += n - len(U[q])
            assert 0 in U[q]
        return count

    while True:
        while narrow():
            pass
        new = set()
        for p, N in orders.items():
            if p in examined or U[p] != {0}:
                continue
            examined.add(p)
            qs = [q for q, n in orders.items() if q != p and not n % p and n % (p * p)]
            if not qs or not N % p or any(not a.red(1 + t * b, p) for b in S):
                continue
            aa, b = logc(S, Q(0), p, N)
            c, d = logc(S, t, p, N)
            det = (aa * d - b * c) % p
            if not det:
                continue
            r = d * N * pow(det, -1, p) % p
            k = -b * N * pow(det, -1, p) % p
            assert ((aa * r + c * k) % p, (b * r + d * k) % p) == (N % p, 0)
            loc[p] = (aa, b, c, d, r, k)
            line = {
                ((sgn + j * r) % p, (j * k) % p) for j in range(p) for sgn in (1, -1)
            }
            domains[p] = domains.get(p, line) & line
            new.add(p)
            for q in qs:
                if (p, q) not in maps:
                    rec = project(S, t, p, q, orders[q], U[q])
                    if rec is not None:
                        maps[p, q] = rec
                        v, w, h = rec
                        added.append([p, q, v, w, list(h.items())])
        if not new:
            break
        print(s, "new forced-prime lines", len(new), flush=True)
    digits = {
        p: [j for j in range(p) if ((1 + j * r) % p, j * k % p) in domains[p]]
        for p, (_, _, _, _, r, k) in loc.items()
    }
    for p, Dp in digits.items():
        assert 0 in Dp
    qs = [q for q in U if U[q] == {0}]
    second = sorted(p for p, d in digits.items() if d == [0])
    P = prod(qs) * prod(second)
    print(
        s,
        len(qs),
        "forced",
        len(second),
        "squares",
        second,
        "digits",
        len(str(P)),
        P,
        flush=True,
    )
    json.dump(
        dict(
            forced=qs,
            squares=second,
            bound=str(P),
            lines=loc,
            digits=digits,
            extra=added,
            final={q: list(v) for q, v in U.items()},
        ),
        open(work / (s + "-lift.json"), "w"),
    )


if __name__ == "__main__":
    for s, I in cases:
        if len(sys.argv) < 3 or s in sys.argv[2:]:
            run(s, I)
