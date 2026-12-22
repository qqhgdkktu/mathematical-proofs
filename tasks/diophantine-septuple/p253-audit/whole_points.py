"""Small rational points on the 32 residual sextics. The search is exploratory."""

from search_points import p, rows, prod, x, Q, isqrt
from csv import DictReader
import sys


def square(z):
    return (
        z >= 0
        and isqrt(z.numerator * z.denominator) ** 2 == z.numerator * z.denominator
    )


def good(T, u):
    return all(square(1 + u * t) for t in T)


H = int(sys.argv[1]) if len(sys.argv) > 1 else 300000
for r in DictReader(open("cases.csv")):
    if r["assessment"] != "unresolved here":
        continue
    s = r["id"]
    T = rows[s]
    f = prod(t.denominator * (t.denominator + t.numerator * x) for t in T)
    expected = {Q(0)} | {-1 / a for a in T}
    raw = {Q(str(c[0])) for c in p.hyperellratpoints(f, H)}
    assert {u for u in expected if max(abs(u.numerator), u.denominator) <= H} <= raw
    assert all(square(prod(1 + t * u for t in T)) for u in raw)
    print(
        s,
        H,
        "extra",
        list(map(str, sorted(raw - expected))),
        "nonzero all six",
        list(map(str, sorted(u for u in raw if u and good(T, u)))),
        "seventh",
        list(map(str, sorted(u for u in raw if u and u not in T and good(T, u)))),
        flush=True,
    )
