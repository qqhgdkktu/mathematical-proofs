"""Independent audit of 105 twists by nested field square tests."""

from sage.all import QQ, PolynomialRing
from itertools import combinations, product
from collections import Counter
import csv
from pathlib import Path

with (Path(__file__).resolve().parents[2] / "unbounded/results.csv").open() as f:
    anchor = next(row for row in csv.reader(f) if row[0] == "S0395")
vertices = [QQ(0)] + [QQ(x) for x in anchor[-6:]]
assert len(set(vertices)) == 7 and all(
    (1 + x * y).is_square() for x, y in combinations(vertices, 2)
)
assert all(not (1 + x * x).is_square() for x in vertices[1:])
R = PolynomialRing(QQ, "t")
t = R.gen()


def split_field(e, f):
    if e.is_square():
        K, r = QQ, e.sqrt()
    else:
        K = QQ.extension(t * t - e, "r")
        r = K.gen()
    if K(f).is_square():
        L, s = K, K(f).sqrt()
    else:
        P = PolynomialRing(K, "u")
        L = K.extension(P.gen() ** 2 - f, "s")
        s = L.gen()
    return L, L(r), s


def classes(V):
    a, d, b, c = V
    e, f = (b - a) / (b - d), (c - a) / (c - d)
    L, r, s = split_field(e, f)
    rank = L.absolute_degree()
    marks = [vertices[0]] + [x for x in vertices[1:] if x not in V]
    # Compare W(v) directly in a field factor, without graph products or Gamma.
    groups = []
    for x in marks:
        v = ((1 + a * x) / (1 + d * x)).sqrt()
        for u in vertices:
            if u in V or u == x:
                continue
            g = (u - a) / (u - d)
            assert (v * v - g) / (1 - g) == (1 + u * x) / (1 + d * x) and (
                (v * v - g) / (1 - g)
            ).is_square()
        W = tuple((vv - r) * (vv - s) / ((1 - r) * (1 - s)) for vv in (v, -v))
        assert W[0] and W[1]
        for j, g in enumerate(groups):
            if any((w * z).is_square() for w, z in product(W, g[0])):
                g.append(W)
                break
        else:
            groups.append([W])
    assert len(groups[0]) == 1
    return rank, len(groups)


counts = Counter()
for quad in combinations(vertices, 4):
    a = quad[0]
    for d in quad[1:]:
        b, c = sorted(q for q in quad if q not in (a, d))
        rank, h = classes((a, d, b, c))
        counts[0 in quad, rank, h] += 1
print(sorted(counts.items()))
