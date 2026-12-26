"""Check the supplied graph covers. The binary array enumeration follows Six Edges, Lemma 3."""

import sys
from collections import Counter
from itertools import combinations as choose
from itertools import permutations
from math import gcd, prod
from pathlib import Path

from screens import B, q

BASE = Path(__file__).resolve().parent


def quartets(r):
    for a, b, c, d in choose(range(r), 4):
        for i, j, k, l in ((a, b, c, d), (a, c, d, b), (a, d, b, c)):
            yield tuple(sorted(tuple(sorted((u, v))) for u in (i, j) for v in (k, l)))


def arrays(r, k):
    """Fix row and column zero, then use a lexicographic row and column order."""
    d = r - 3

    def allowed(v):
        return d <= v.bit_count() <= k - d

    pool = [v for v in range(1, 2 ** (k - 1)) if allowed(v)]

    def walk(S, tail):
        if len(S) == r:
            yield S
            return
        for i, v in enumerate(tail):
            if len(S) + len(tail) - i < r:
                break
            # Descending bit significance. Two columns with equal prefix
            # cannot have the bit pattern 10 at the new row.
            if any(
                (v >> j) & 3 == 2 and all((s >> j) & 3 in (0, 3) for s in S)
                for j in range(k - 2)
            ):
                continue

            def fits(w, v=v):
                if not allowed(v ^ w):
                    return False
                for a, b in choose(S, 2):
                    for x, y in ((a ^ b, v ^ w), (a ^ v, b ^ w), (a ^ w, b ^ v)):
                        if not (x & y and x & ~y and y & ~x):
                            return False
                return True

            yield from walk(S + [v], [w for w in tail[i + 1 :] if fits(w)])

    yield from walk([0], pool)


def families(r):
    """Retain every collision of minimum length, then restore all vertex labels."""
    k = r + 4
    edges = list(choose(range(r), 2))
    blocks = [list(choose(range(len(edges)), v)) for v in (2, 3)]
    digits = [sum(4**j for j in range(k) if v >> j & 1) for v in range(1 << k)]
    signatures = set()
    counts = Counter()
    for S in arrays(r, k):
        ds = [digits[S[i] ^ S[j]] for i, j in edges]
        found = set()
        for ts in blocks:
            seen = {}
            for I in ts:
                v = sum(ds[i] for i in I)
                for J in seen.get(v, []):
                    assert set(I).isdisjoint(J)
                    found.add(tuple(sorted(I + J)))
                seen.setdefault(v, []).append(I)
            if found:
                break
        assert found
        signatures.add(tuple(sorted(found)))
        counts[len(next(iter(found)))] += 1
    assert counts == {6: {4: 2748, 6: 4302}, 7: {4: 1244, 6: 11596}}[r]
    pos = {e: i for i, e in enumerate(edges)}
    maps = [
        [pos[tuple(sorted((p[i], p[j])))] for i, j in edges]
        for p in permutations(range(r))
    ]
    families = set()
    while signatures:
        x = signatures.pop()
        orbit = {tuple(sorted(tuple(sorted(p[i] for i in F)) for F in x)) for p in maps}
        signatures -= orbit
        families.update(orbit)
    assert len(families) == {6: 424, 7: 12348}[r]
    return edges, sorted(families)


def read(key):
    path = BASE / (key + ".in")
    with path.open() as f:
        name, r, *nums = f.readline().split()
        assert name == key and r == "7"
        assert [int(x) for x in nums[:-1]] == list(B)
        assert f.readline().strip() == "0"
        L = []
        for line in f:
            n, *flat, h = map(int, line.split())
            E = tuple(zip(flat[::2], flat[1::2], strict=True))
            assert len(E) == n and n in (4, 6) and len(set(E)) == n
            assert all(0 <= i < j < 7 for i, j in E)
            L.append((E, h))
        assert len({g for g, _ in L}) == len(L) == int(nums[-1])
    return L


def factor(n):
    n = abs(n)
    p = 2
    assert n
    while n > 1:
        assert p <= 1289
        while n % p == 0:
            yield p
            n //= p
        p += 1


def checks():
    assert q == 16365175353521923500 and gcd(*B) == 1
    E, F = families(7)
    D = {e: list(factor(B[e[1]] - B[e[0]])) for e in E}
    assert sorted(g for g, h in read("four")) == sorted(quartets(7))
    k11 = read("k11")
    H = {tuple(sorted(E.index(e) for e in g)) for g, h in k11}
    assert all(H.intersection(x) for x in F)
    assert Counter(len(g) for g, h in k11) == {4: 68, 6: 53}
    for key in ("four", "k11"):
        for g, h in read(key):
            exponents = Counter(p for e in g for p in D[e])
            assert prod(v + 1 for v in exponents.values()) == h
    print("All four-cycles and all 12,348 complete families covered.")


def audit(path):
    lines = Path(path).read_text().splitlines()
    assert len(lines) == 226
    for key, target in [
        ("four", (105, 2399901425088, 159713810496)),
        ("k11", (121, 16843281235392, 608389484928)),
    ]:
        G = read(key)
        rows = [l.split() for l in lines if l.startswith(key + " ")]
        for j, ((g, h), row) in enumerate(zip(G, rows, strict=True)):
            pos, raw, volume, short, last = map(int, row[1:])
            assert (pos, raw, last) == (j, h, 0) and 0 <= short <= volume <= 64 * raw
        assert (
            len(rows),
            sum(int(r[2]) for r in rows),
            sum(int(r[3]) for r in rows),
        ) == target
    return [(v[0], *map(int, v[1:4])) for v in (s.split() for s in lines)]


if __name__ == "__main__":
    if len(sys.argv) == 1:
        checks()
    else:
        assert len(sys.argv) == 3 and audit(sys.argv[1]) == audit(sys.argv[2])
        print("Both divisor screens agree, zero survivors.")
