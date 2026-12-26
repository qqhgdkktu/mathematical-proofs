"""Audit the coverage ledger and the residual S4133 twist."""

import csv
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations as choose
from pathlib import Path

import triples as t
from examples import root, rows


def check():
    data = dict(rows())
    masks = list(choose(range(6), 2))
    clean = set()
    counts = Counter()
    residual = []
    for i, line in enumerate(Path("quartets.txt").read_text().splitlines()):
        id, *codes = line.split()
        assert id == f"S{i:04}" and len(codes) == 15
        if all(x.isdecimal() for x in codes):
            clean.add(id)
        for (u, v), x in zip(masks, codes):
            if x.isdecimal():
                assert int(x) <= 503 and t.small_prime(int(x))
                counts["certified"] += 1
            else:
                assert x == "U" or x == "D281"
                counts[x] += 1
                residual.append((id, u, v, x))
    assert i == 4387 and len(clean) == 4018
    assert counts == {"certified": 64232, "U": 1587, "D281": 1}
    assert [r for r in residual if r[-1] == "D281"] == [("S4133", 0, 5, "D281")]
    assert {
        r["id"] for r in csv.DictReader(open("../point-lists/rows126.csv"))
    } <= clean
    print("4+2", dict(counts), "all 15 resolved on", len(clean), "rows")
    with open("remaining.csv", "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(("id", "i", "j", "status"))
        w.writerows(residual)
    a, *M, b = data["S4133"]
    assert a * b == -1
    C = []
    for x in M:
        A = root(281 * (a - x) / (a - b))
        B = root(281 * (x - b) / (a - b))
        C.append(B / A)
    assert C == [Q(3944, 875), Q(16, 5), Q(241000, 472787), Q(5, 16)]
    print("S4133 coefficients", *C)
    mult = Counter()
    n = Counter()
    seen = set()
    for r in csv.DictReader(open("examples.csv")):
        key = r["id"], Q(r["z"])
        assert key not in seen
        seen.add(key)
        mult[r["id"]] += 1
        n[int(r["score"])] += 1
    assert n == {117: 37, 126: 87711, 129: 13, 160: 88}
    assert len(mult) == 4388 and min(mult.values()) == 15
    print(
        "witnesses",
        len(seen),
        dict(n),
        "min",
        min(mult.values()),
        "max",
        max(mult.values()),
    )


if __name__ == "__main__":
    check()
