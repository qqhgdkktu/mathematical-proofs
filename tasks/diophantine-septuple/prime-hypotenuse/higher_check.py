"""Recheck the positive certificates with m-independent inputs and reduction.

A zero flag expresses only a missing certificate, never positive rank.
"""

import csv
import sys
from collections import Counter
from functools import lru_cache
from math import gcd, isqrt

from cypari2 import Pari

if not __debug__:
    raise RuntimeError("Run without -O")
pari = Pari()
pari("default(nbthreads,1)")


def prime(q):
    return q > 1 and all(q % p for p in range(2, isqrt(q) + 1))


SMALL = [i for i in range(5, 401) if prime(i)]


@lru_cache(maxsize=40000)
def order(p, a, b):
    # Number of points of y^2 = x(x+a)(x+b) over F_p including infinity.
    squares = {k * k % p for k in range(p)}
    return 1 + sum(
        int(z in squares) * (1 + int(z != 0))
        for z in (x * (x + a) * (x + b) % p for x in range(p))
    )


def reduction(a, b, expected):
    g = 0
    for p in SMALL:
        if (a * b * (a - b)) % p == 0:
            continue
        g = gcd(g, order(p, a % p, b % p))
        if expected % g == 0:
            return p
    raise ArithmeticError((a, b, g, expected))


def checkzero(a, b, torsion, dim):
    M = pari.ellminimalmodel(pari.ellinit([0, a + b, 0, a * b, 0]))
    result = pari.ellrank(M)
    assert int(result[1]) == 0 and int(result[2]) + 2 == dim
    assert int(pari.elltors(M)[0]) == torsion
    # Reduction can see extra 2-torsion on isogenous curves. A bound of
    # eight suffices on every auxiliary curve, whose full 2-torsion is rational.
    return reduction(a, b, max(8, torsion))


def check(path, smallfile):
    seen = set()
    counts = Counter()
    maxprime = 0
    matched = set()
    with open(smallfile) as f:
        base = {int(r["w"]): r for r in csv.DictReader(f)}
    with open(path) as f:
        rows = list(csv.DictReader(f))
    for row in rows:
        w, u, v, m, n, d4, d2, dp, dm, cd, plus, minus = map(int, row.values())
        assert w <= 100000 and w not in seen and prime(w)
        assert w == m * m + n * n and u == m * m - n * n and v == 2 * m * n
        assert u * u + v * v == w * w and gcd(u, v) == 1 and u % 2 == 1
        assert all(q in (0, 1) for q in (cd, plus, minus))
        seen.add(w)
        if w in base:
            assert cd == 1 and d4 == d2 == 2
            assert list(map(int, base[w].values())) == [w, u, v, m, n, d4, d2, dp, dm]
            matched.add(w)
        assert d4 == d2 + int(v % 8 == 0)
        maxprime = max(maxprime, checkzero(u**4, v**4, 16, d4))
        for flag, a, b, torsion, dim in [
            (cd, u * u, v * v, 8, d2),
            (plus, 2 * u * v, w * w, 4, dp),
            (minus, -2 * u * v, w * w, 4, dm),
        ]:
            if flag:
                maxprime = max(maxprime, checkzero(a, b, torsion, dim))
                counts["aux checked"] += 1
        counts["excluded"] += int(cd or plus or minus)
        counts["signs"] += int(plus and minus)
        counts["CD"] += cd
        counts["plus"] += plus
        counts["minus"] += minus
        counts["all"] += int(cd and plus and minus)
        counts["no certificate"] += int(not (cd or plus or minus))
    assert matched == set(base) and len(matched) == 510
    assert len(seen) == 1460 and counts["excluded"] == 1012
    assert (
        counts["CD"],
        counts["plus"],
        counts["minus"],
        counts["signs"],
        counts["all"],
    ) == (657, 352, 342, 75, 34)
    print("All rank-zero flags confirmed on minimal models.")
    print("Base", len(seen), "largest reduction prime used", maxprime)
    print(counts)


if __name__ == "__main__":
    check(sys.argv[1], sys.argv[2])
