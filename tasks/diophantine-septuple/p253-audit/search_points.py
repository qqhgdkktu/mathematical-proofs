"""Exploratory PARI search on 192 residual five-factor curves. No rank conclusion from a miss."""

from fractions import Fraction as Q
import json
from itertools import combinations
from math import prod, isqrt
from cypari2 import Pari
import sys

if not __debug__:
    raise RuntimeError("Assertions required")
p = Pari()
p.allocatemem(128 * 1024 * 1024, silent=True)
x = p("x")
rows = {r["id"]: list(map(Q, r["entries"])) for r in json.load(open("rows.json"))}


def test(s, I, H):
    T = rows[s]
    S = [T[int(i) - 1] for i in I]
    t = next(a for a in T if a not in S)
    f = prod(a.denominator * (a.denominator + a.numerator * x) for a in S)
    F = p.hyperellratpoints(f, H)
    raw = {Q(str(c[0])) for c in F}
    for u in raw:
        r = prod(1 + u * a for a in S)
        assert (
            r >= 0
            and isqrt(r.numerator * r.denominator) ** 2 == r.numerator * r.denominator
        )
    expected = {Q(0), t} | {-1 / a for a in S}
    assert {u for u in expected if max(abs(u.numerator), u.denominator) <= H} <= raw
    print(
        s,
        I,
        "height",
        H,
        "abscissae",
        len(raw),
        "other",
        list(map(str, sorted(raw - expected))),
        flush=True,
    )


if __name__ == "__main__":
    import csv

    H = int(sys.argv[1]) if len(sys.argv) > 1 else 300000
    print("PARI", p("version()"), flush=True)
    for r in csv.DictReader(open("cases.csv")):
        if r["assessment"] == "unresolved here":
            for I in combinations("123456", 5):
                test(r["id"], "".join(I), H)
