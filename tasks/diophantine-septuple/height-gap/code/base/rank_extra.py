"""Finite reductions of marked divisor classes on five-factor quotients."""

import ast, sys, json
from fractions import Fraction as Q
from pathlib import Path
from math import prod
from itertools import product

sys.path.insert(0, str(Path(__file__).resolve().parent / "pair-review"))
import projection as a
from rank_screen import primes, sqrt

if not __debug__:
    raise RuntimeError("Assertions required")
rows = {r["id"]: list(map(Q, r["entries"])) for r in json.load(open("rows.json"))}
bounds = {
    (s, i): u for s, i, u, _ in map(json.loads, open("logs/rank-witnesses.jsonl"))
}


def test(s, I, L):
    T = rows[s]
    S = [T[int(i) - 1] for i in I]
    Z = [Q(0), next(t for t in T if t not in S)] + L
    assert len(set(Z)) == len(Z)
    for u in Z:
        assert sqrt(prod(1 + u * t for t in S)) > 0
    for u in L:
        assert any(((1 + u * t) < 0 or not issq(1 + u * t)) for t in T) or u in T, (
            s,
            I,
            u,
        )
    n = len(Z)
    r = 3
    ker = list(product(range(r), repeat=n))
    flagged = []
    excl = None
    for q in primes(300):
        if any(t.denominator % q == 0 or t.numerator % q == 0 for t in S) or any(
            t.denominator % q == 0 for t in Z
        ):
            continue
        if len({a.red(t, q) for t in S}) != 5:
            continue
        N = a.count(S, q)
        if N % r:
            if not excl:
                excl = q
        else:
            F = a.poly(S, q)
            G = [a.multiple(a.point(S, t, q), N // r, F, q) for t in Z]
            if all(g == a.O for g in G):
                continue

            def image(c):
                w = a.O
                for g, i in zip(G, c):
                    if i:
                        w = a.add(
                            w, g if i == 1 else (g[0], [(-t) % q for t in g[1]]), F, q
                        )
                return w

            right = [c for c in ker if image(c) == a.O]
            if len(right) < len(ker):
                flagged.append(q)
            ker = right
        if len(ker) == 1 and excl:
            break
    assert excl
    m = next(j for j in range(n + 1) if r**j == len(ker))
    assert n - m <= bounds[s, I]
    print(
        s,
        I,
        "lower",
        n - m,
        "upper",
        bounds[s, I],
        "kernel",
        len(ker),
        "torsion test",
        excl,
        "projection primes",
        flagged,
        flush=True,
    )


def issq(z):
    from math import isqrt

    n = z.numerator * z.denominator
    return n >= 0 and isqrt(n) ** 2 == n


if __name__ == "__main__":
    for l in open("logs/search.log"):
        if l.startswith("S") and not l.strip().endswith("[]"):
            s, i = l.split()[:2]
            if len(sys.argv) > 1 and s not in sys.argv[1:]:
                continue
            test(s, i, list(map(Q, ast.literal_eval(l.split("other ")[1]))))
