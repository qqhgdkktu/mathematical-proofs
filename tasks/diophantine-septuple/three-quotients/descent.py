"""Verify the 21 split quintic descents and isolate collision primes."""

import json
from functools import lru_cache
from itertools import combinations
from math import prod

from arithmetic import ROOT, F, anchors, outer, prime, red, sqrtq

# isort: split
# arithmetic installs the sibling quadratic3457 directory first.
from data import valuation
from selmer import rank, square_code

LUCAS = json.loads((ROOT / "primes.json").read_text())


@lru_cache(None)
def proved(q):
    if q < 10**7:
        return prime(q)
    g, raw = LUCAS[str(q)]
    fac = {int(t): e for t, e in raw.items()}
    assert len(fac) == len(raw) and all(
        2 <= t < q and e >= 1 and proved(t) for t, e in fac.items()
    )
    assert prod(t**e for t, e in fac.items()) == q - 1
    return pow(g, q - 1, q) == 1 and all(pow(g, (q - 1) // t, q) != 1 for t in fac)


def local(roots, x, q, b):
    # For a branch point its own coordinate is the derivative.
    v = [x - r if x != r else prod(x - y for y in roots if y != r) for r in roots]
    assert square_code(prod(v), q) == 0
    return sum(square_code(t, q) << (b * i) for i, t in enumerate(v[:4]))


def dimension(roots, packet):
    primes = sorted(int(q) for q in packet if q != "0")
    assert set(packet) == {str(q) for q in [0, *primes]}
    residual = 2 * prod(abs(x - y) for x, y in combinations(roots, 2))
    loc = []
    glob = [0] * (4 * (len(primes) + 1))
    offset = 0
    for q in [0, *primes]:
        if q:
            assert proved(q) and residual % q == 0
            residual //= q ** valuation(residual, q)
        b = 1 if not q else 3 if q == 2 else 2
        rows = [local(roots, F(x), q, b) for x in packet[str(q)]]
        assert len(rows) == rank(rows) == 2 * b
        loc.extend(t << offset for t in rows)
        for k, g in enumerate([-1, *primes]):
            t = square_code(g, q)
            for i in range(4):
                glob[4 * k + i] |= t << (offset + b * i)
        offset += 4 * b
    assert residual == 1 and offset == 2 * len(glob) == 2 * len(loc)
    assert rank(glob) == len(glob)
    return offset - rank(loc + glob), primes


def joint_edges(values, primes):
    edges = {}
    for q in sorted(primes):
        if q == 2 or any((t.numerator * t.denominator) % q == 0 for t in values):
            continue
        pairs = [
            (i, j)
            for i, j in combinations(range(6), 2)
            if red(values[i], q) == red(values[j], q)
        ]
        if len(pairs) != 1:
            continue
        i, j = pairs[0]
        if i < 3 <= j and valuation((values[i] - values[j]).numerator, q) % 2:
            edges.setdefault((i, j - 3), q)
    return edges


BOUNDS = {
    3: [3, 2, 3],
    5: [3, 3, 2],
    7: [3, 2, 4],
    9: [4, 2, 3],
    11: [2, 2, 5],
    13: [3, 4, 5],
    15: [2, 3, 3],
}


def verify():
    print("h j support Sel2 upper")
    for h, bounds in BOUNDS.items():
        u = outer(h)
        all6 = [*anchors, *u]
        assert len(set(all6)) == 6 and all(all6)
        for x, y in combinations(all6, 2):
            sqrtq(1 + x * y)
        primes = set()
        for j in range(3):
            meta = json.loads((ROOT / "packets" / f"{h}-{j}.json").read_text())
            w = meta["roots"]
            t = [
                a
                for a in (u[0], anchors[0], anchors[1], u[1], anchors[2], u[2])
                if a != u[j]
            ]
            assert len(w) == len(set(w)) == 5 and all(type(r) is int for r in w)
            V = (w[1] - w[0]) / (1 / t[0] - 1 / t[1])
            U = w[0] + V / t[0]
            assert [U - V / a for a in t] == w and sqrtq(V**5 / prod(t))
            n, s = dimension(w, meta["selmer"])
            assert n == bounds[j] + 4
            print(h, j, len(s), n, n - 4)
            primes.update(s)
        edges = joint_edges(all6, primes)
        assert len(edges) == (8 if h == 3 else 9)
        print(
            "anchor rows, outer columns:",
            [[edges.get((i, k)) for k in range(3)] for i in range(3)],
        )
    packet = meta["selmer"]
    packet["2"][-1] = packet["2"][0]
    try:
        dimension(w, packet)
    except AssertionError:
        print("Duplicate dyadic witness rejected.")
    else:
        raise AssertionError("Negative control failed")


if __name__ == "__main__":
    verify()
