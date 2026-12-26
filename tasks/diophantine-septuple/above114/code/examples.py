"""Finite witness construction. All scores checked by integer arithmetic."""

import csv
import hashlib
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from fractions import Fraction as Q
from itertools import combinations as choose
from math import comb, isqrt, prod
from pathlib import Path

import triples as t


def rows():
    path = Path(sys.argv[1])
    assert hashlib.sha256(path.read_bytes()).hexdigest() == t.DIGEST
    for i, r in enumerate(csv.DictReader(path.open())):
        B = tuple(map(Fraction, r["entries"].split()))
        assert r["id"] == f"S{i:04}" and len(set(B)) == 6 and B == tuple(sorted(B))
        yield r["id"], B


def square(z):
    n = z.numerator * z.denominator
    return n >= 0 and isqrt(n) ** 2 == n


def root(z):
    assert square(z)
    return Q(isqrt(z.numerator * z.denominator), z.denominator)


def regular(Q4):
    a = sum(Q4)
    b = sum(x * y for x, y in choose(Q4, 2))
    c = sum(prod(t) for t in choose(Q4, 3))
    d = prod(Q4)
    H, K, C = a * (1 + d) + 2 * c, (1 - d) ** 2, a * a - 4 * (1 + b + d)
    if K:
        D = root(H * H - K * C)
        return {(H + D) / K, (H - D) / K}
    if H:
        return {C / (2 * H)}
    assert C
    return set()


def assess(B, z):
    F = [1 + u * z for u in B]
    special = {
        i: j for i, x in enumerate(B) for j, y in enumerate(B) if i != j and x * y == -1
    }
    S = {i for i, f in enumerate(F) if square(f)}
    p = sum(square(a * b) for a, b in choose(F, 2))
    score = (
        90
        + 4 * p
        + sum(comb(len(S) - 1 + (i in special and special[i] not in S), 2) for i in S)
    )
    return score, len(S), int(0 in F), p


def main():
    data = list(rows())
    index = defaultdict(set)
    for label, B in data:
        assert all(square(1 + x * y) for x, y in choose(B, 2))
        for sign in [1, -1]:
            T = tuple(sorted(sign * x for x in B))
            for U in choose(T, 4):
                index[U].update(set(T) - set(U))
    positives = Counter()
    counts = Counter()
    all_labels = defaultdict(set)
    print("id,z,score,s,zero,p,source")
    for label, B in data:
        cand = defaultdict(set)
        for t0 in B:
            cand[-1 / t0].add("root")
        for U in choose(B, 4):
            for z in index[U]:
                cand[z].add("four")
            for z in regular(U):
                cand[z].add("regular")
        for z, ways in sorted(cand.items()):
            if z in B or not z:
                continue
            n, s, zero, p = assess(B, z)
            assert ("root" in ways) == bool(zero)
            if "regular" in ways or "four" in ways:
                assert s >= 4
            if n > 114:
                a = (n, s, zero, p)
                positives[a] += 1
                all_labels[a].add(label)
                print(label, z, n, s, zero, p, "+".join(sorted(ways)), sep=",")
            counts[("+".join(sorted(ways)), n > 114)] += 1
    print("candidate pool", counts, file=sys.stderr)
    print(
        "positive multiplicities",
        [(k, v, len(all_labels[k])) for k, v in sorted(positives.items())],
        file=sys.stderr,
    )
    print("rows", len(set.union(*all_labels.values())), file=sys.stderr)


if __name__ == "__main__":
    main()
