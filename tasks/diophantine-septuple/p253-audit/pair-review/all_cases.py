"""Cross-check all preliminary residue restrictions and digit sieves by Cantor addition.
The rational log directions, orders and choice of primes are shared inputs.
Run from the root of the bundle.
"""

import json, sys
from fractions import Fraction as Q
from pathlib import Path
from itertools import product
from math import prod
from functools import lru_cache
import projection as a

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import two_jacobians as h

if not __debug__:
    raise RuntimeError("Assertions required")
rows = {r["id"]: tuple(map(Q, r["entries"])) for r in json.load(open("rows.json"))}


def quotient(t, i):
    S = [t[int(k) - 1] for k in i]
    return S, next(x for x in t if x not in S)


@lru_cache(maxsize=256)
def factors(s, i, q, r):
    a.X = rows[s]
    S, t = quotient(a.X, i)
    N = a.count(S, q)
    assert N % r == 0 and q != r
    F = a.poly(S, q)

    def cut(D):
        return a.multiple(D, N // r, F, q)

    A = cut(a.point(S, 0, q))
    B = cut(a.point(S, t, q))
    assert a.multiple(A, r, F, q) == a.multiple(B, r, F, q) == a.O
    images = {}
    roots = {z * z % q: z for z in range(q)}
    for x in a.allowed(q):
        if x is None:
            images.setdefault(a.cls(a.O), set()).add(x)
            continue
        y = roots[prod(1 + x * a.red(z, q) for z in S) % q]
        for u in {y, -y % q}:
            pt = cut(([(-x) % q, 1], [u]))
            images.setdefault(a.cls(pt), set()).add(x)
    return A, B, F, images


def grid(s, i, q, r):
    A, B, F, imgs = factors(s, i, q, r)
    left = a.O
    grid = {}
    ker = set()
    for j in range(r):
        z = left
        for k in range(r):
            if z == a.O:
                ker.add((j, k))
            if a.cls(z) in imgs:
                grid[j, k] = imgs[a.cls(z)]
            z = a.add(z, B, F, q)
        assert z == left
        left = a.add(left, A, F, q)
    assert left == a.O
    return grid, ker


def check(row):
    s, I, actions, stages = row
    a.X = rows[s]
    opts = {}
    for i, r, primes, target in actions:
        v = set(product(range(r), repeat=2))
        ker = v.copy()
        for q in sorted(set(primes + [target])):
            g, k = grid(s, i, q, r)
            v.intersection_update(g)
            ker.intersection_update(k)
            if q == target:
                idx = g
        assert ker == {(0, 0)} and (1, 0) in v
        opts.setdefault(target, set(a.allowed(target))).intersection_update(
            set().union(*(idx[z] for z in v))
        )
    for p, qs in stages:
        assert opts.get(p, set(a.allowed(p))) == {0}
        remaining = set(range(p))
        trace = [p]
        d = {}
        for i, q in qs:
            if i not in d:
                h.initialize(s, i)
                d[i] = h.measure(p)[0]
            r, t = d[i]
            A, B, F, imgs = factors(s, i, q, p)
            step = a.add(a.multiple(A, r, F, q), a.multiple(B, t, F, q), F, q)
            z = A
            out = set()
            for k in range(p):
                if k in remaining and a.cls(z) in imgs:
                    if q not in opts or imgs[a.cls(z)] & opts[q]:
                        out.add(k)
                z = a.add(z, step, F, q)
            assert z == A and 0 in out
            remaining = out
            trace.append(len(remaining))
            if (s, p, q) == ("S1566", 59, 47):
                assert remaining == {0}
                opts[47] = imgs[a.cls(A)]
        expected = (
            {0, 19, 46, 47, 50, 93, 98, 109, 115, 116, 119, 131}
            if s == "S0045"
            else {0}
        )
        assert remaining == expected, (s, p, remaining)
        print(s, p, trace, sorted(remaining), flush=True)


for row in json.load(open("targets.json")):
    if len(sys.argv) == 1 or row[0] in sys.argv[1:]:
        check(row)
