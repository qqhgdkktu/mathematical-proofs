"""Optional replication of two comparisons against the original data supplements."""

import csv
import hashlib
import json
import sys
import zipfile
from collections import Counter
from pathlib import Path

from input_row import A, Q, choose, isqrt, lcm, square
from regular import R


def bank(path):
    with zipfile.ZipFile(path) as z:
        raw = z.read("data_bundle.json")
    assert (
        hashlib.sha256(raw).hexdigest()
        == "9613e7f2f2e1ad73b19631051cbc91b71f3b157450a2e8581bf67dd19c3e77f1"
    )
    rows = json.loads(raw)["rq0_245"]
    assert len(rows) == 245
    allrows = Counter()
    for row in rows:
        y = tuple(map(Q, row["entries"]))
        assert len(set(y)) == 6 and 0 not in y
        assert all(square(1 + x * w) for x, w in choose(y, 2))
        t = tuple(sum(R(u) == 0 for u in choose(y, k)) for k in (3, 4, 5, 6))
        assert t[:3] == (row["n3"], row["n4"], 0)
        if t[1] == 0:
            allrows[t] += 1
        if sum(t) == 0:
            assert y == A
    assert allrows == {(0, 0, 0, 1): 15, (1, 0, 0, 0): 1, (0, 0, 0, 0): 1}
    print("17 rows without R4 or R5:", dict(allrows))


def coeff(H):
    E = [1, 0, 0, 0, 0]
    for x in H:
        for i in range(4, 0, -1):
            E[i] += E[i - 1] * x
    _, a, b, c, d = E
    return (
        -5,
        4 * a,
        2 * a * a - 8 * b,
        4 * a**3 - 16 * a * b + 32 * c,
        -5 * a**4 + 24 * a * a * b - 16 * b * b - 32 * a * c + 64 * d,
    )


def scale(U):
    L = lcm(*(x.denominator for x in U))
    return L, [int(x * L) for x in U]


def centered(J):
    assert len(J) <= 6
    S = sum(J)
    v = [6 * x - S for x in J + [0] * (6 - len(J))]
    return sum(x * x for x in v) ** 2 - 4 * sum(x**4 for x in v)


def barrier(U, primes):
    L, J = scale(U)
    g = coeff(J)
    for r in (-3, -1, 0, 1, 7):
        assert centered(J + [r]) == 324 * sum(v * r ** (4 - i) for i, v in enumerate(g))
    for p, S in primes:
        if L % p == 0:
            continue
        a, b, c, d, e = [v % p for v in g]
        if not any(
            ((((a * z + b) * z + c) * z + d) * z + e) % p == 0
            and all((L * L + z * h) % p in S for h in J)
            for z in range(p)
        ):
            return p
    raise ArithmeticError(U)


def catalogue(path):
    assert (
        hashlib.sha256(path.read_bytes()).hexdigest()
        == "d10995b7a9c7158d4530970ab25bce1da10957dc8c75fff2da132891b2ac6496"
    )
    Y = [
        tuple(map(Q, t["entries"].split()))
        for t in csv.DictReader((path).read_text().splitlines())
    ]
    assert len(Y) == 4388
    assert all(
        len(set(y)) == 6 and all(y) and all(square(1 + x * z) for x, z in choose(y, 2))
        for y in Y
    )
    primes = [
        (p, {r * r % p for r in range(p)})
        for p in range(7, 62)
        if all(p % d for d in range(2, isqrt(p) + 1))
    ]
    for m, expected in [(4, 65606), (5, 26286), (6, 4388)]:
        distinct = {u for y in Y for u in choose(y, m)}
        assert len(distinct) == len({frozenset(t) for t in distinct}) == expected
        if m >= 5:
            assert not any(centered(scale(u)[1]) == 0 for u in distinct)
        if m < 6:
            H = Counter(barrier(u, primes) for u in distinct)
            print(m, len(distinct), max(H), sorted(H.items()))


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(
            "Pass paper 233 v1 supplement.zip and paper 109 v2 sextuples.csv"
        )
    bank(Path(sys.argv[1]))
    catalogue(Path(sys.argv[2]))
