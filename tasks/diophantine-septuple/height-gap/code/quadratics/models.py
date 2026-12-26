from cypari2 import Pari
from fractions import Fraction as Q
import csv, os
from math import prod, gcd
from pathlib import Path

p = Pari()
p.allocatemem(240000000, silent=True)
x = p("x")


def slopes(s, i):
    r = next(
        k
        for k in csv.DictReader(open(Path(os.environ["S"]) / "cases.csv"))
        if k["id"] == s
    )
    return [Q(r["t" + j]) for j in i]


def get(s, i):
    T = slopes(s, i)
    f = prod(t.denominator * (t.denominator + t.numerator * x) for t in T)
    p("M=0")
    g = p(f"hyperellminimalmodel({f},&M)")
    M = p("M[2]")
    h = g[1] ** 2 + 4 * g[0]
    m = p(f"hyperellred({h},&M)")
    M = M * p("M[2]")
    h = m
    return M, h


def forms(s, i, M):
    T = slopes(s, i)
    if len(T) == 5:
        T.append(Q(0))
    pairs = []
    content = 1
    for t in T:
        n, d = t.as_integer_ratio()
        a, b = [int(n * M[0, j] + d * M[1, j]) for j in range(2)]
        u = gcd(a, b)
        content *= d * u
        pairs.append((a // u, b // u))
    return pairs, int(p.core(content))
