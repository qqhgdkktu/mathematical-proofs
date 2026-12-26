"""Simultaneous rank lower bounds on the 294 quintic Jacobians."""

import json, sys
from fractions import Fraction as Q
from pathlib import Path
from math import prod, isqrt

sys.path.insert(0, str(Path(__file__).resolve().parent / "fullcurve"))
from directions import tangent, times
from verify import group_order
from rank_screen import primes, norm, sqrt


def logc(B, s, p, N):
    f = [1]
    c = sqrt(prod(1 + t * s for t in B))
    for t in B:
        f = times(f, [1, norm(t / (1 + s * t), p * p)])
    f = [x % (p * p) for x in f]
    (r, t), _, _ = tangent(f, p, N)
    return norm(r / c, p), norm((s * r + t) / c, p)


def lower(B, s):
    for p in primes(180):
        if (
            p < 17
            or s.denominator % p == 0
            or any(
                a.denominator % p == 0
                or a.numerator % p == 0
                or (1 + s * a).numerator % p == 0
                for a in B
            )
        ):
            continue
        t = [norm(a, p) for a in B]
        if len(set(t)) != 5:
            continue
        rs = [-pow(x, -1, p) % p for x in t]
        squares = {z * z % p for z in range(p)}
        n = (
            1
            + 5
            + 2 * sum(prod(1 + a * x for a in t) % p in squares - {0} for x in range(p))
        )
        N = group_order(rs, p, n)
        if N % p == 0:
            continue
        try:
            u, v = logc(B, 0, p, N)
            w, z = logc(B, s, p, N)
        except ArithmeticError:
            continue
        if (u * z - v * w) % p:
            return p, N, u, v, w, z


if __name__ == "__main__":
    from itertools import combinations

    assert __debug__
    for r in json.load(open("rows.json")):
        if r["ct_status"] == "RANK_ONE":
            continue
        T = list(map(Q, r["entries"]))
        for I in combinations(range(6), 5):
            B = [T[i] for i in I]
            s = next(a for a in T if a not in B)
            ans = lower(B, s)
            print(
                json.dumps([r["id"], "".join(str(j + 1) for j in I), ans]), flush=True
            )
