"""Finite local data in a moving coordinate at 83, using the Paper 225 ladder."""

import json
import math
import sys
from functools import lru_cache
from pathlib import Path

import cantor
from arithmetic import ROOT, P, S, entries, mul, outer, point

# isort: split
# arithmetic installs the sibling quadratic3457 directory first.
import check_flynn
import kummer as km
from height import ex, mult, red

p = 83
m = p * p
tables = json.loads((ROOT / "forms83.json").read_text())


def model(h, j):
    t, z = entries(h, j)
    c = math.prod(t)
    roots = [red(-c / a, m) for a in t]
    assert red(c, p) and len({a % p for a in roots}) == 5
    return red(c, m), roots, red(z, m)


@lru_cache(None)
def cardinality(rs):
    chi = [0] + [1 if pow(i, (p - 1) // 2, p) == 1 else -1 for i in range(1, p)]
    d = chi.index(-1)
    n = p + 1 + sum(chi[math.prod(x - t for t in rs) % p] for x in range(p))
    n2 = (
        p * p
        + 1
        + sum(
            chi[math.prod((x - t) ** 2 - d * y * y for t in rs) % p]
            for x in range(p)
            for y in range(p)
        )
    )
    assert (n * n + n2) % 2 == 0
    return (n * n + n2) // 2 - p


def forms(h, j, source=None):
    _, rs, _ = model(h, j)
    key = f"{h}-{j}"
    if source is not None:
        check_flynn.D = Path(source)
        B, D = check_flynn.forms(km.coeffs(rs))

        def encode(t):
            return {"".join(map(str, v)): a % m for v, a in t.items() if a % m}

        return {
            "B": {
                str(i) + str(k): encode(B[i, k]) for i in range(4) for k in range(i, 4)
            },
            "delta": [encode(D[i]) for i in range(4)],
        }
    return tables[key]


def unit_log(x):
    assert x % p
    return (1 - pow(x, p - 1, m)) // p % p


def row(h, j):
    c, rs, z = model(h, j)
    raw = forms(h, j)
    km.delta = {i: km.decode(a) for i, a in enumerate(raw["delta"])}
    km.B = {
        (i, k): km.decode(raw["B"][str(min(i, k)) + str(max(i, k))])
        for i in range(4)
        for k in range(4)
    }
    n = cardinality(tuple(sorted(a % p for a in rs)))
    assert n % p

    def theta(x):
        return km.theta(c * x % m)

    def loc(x):
        v = mult(theta(x), n, m)
        assert not any(a % p for a in v[:-1])
        return (unit_log(v[-1]) * pow(n, -2, p)) % p

    def log(x):
        w = x * c % m
        # Choose the sign of the ordinate of the original quintic by reduction.
        a = math.prod(w - t for t in rs) * pow(c, -4, p) % p
        y = next(r for r in range(1, p) if r * r % p == a)
        Z = y * c * c % p
        v = mult(theta(x), n + 1, m)
        i, b, d, e = [a * pow(v[1], -1, m) % m for a in v]
        assert i == 0 and b == 1 and (d - w) % p == (e - w * w) % p == 0
        s = (d - w) // p * pow(Z * n, -1, p) % p
        t = ((e - w * w) // p * pow(Z * n, -1, p) - w * s) % p
        return s * c % p, t

    return n, (loc(p) - loc(0)) % p, log(0), log(z)


def eloc():
    def e(x):
        v = mult(ex(x), 42, m)
        assert v[0] % p == 0
        return unit_log(v[1]) * pow(42, -2, p) % p

    return (e(p) - e(0)) % p


def cases():
    for r in [1, 3, 5]:
        for j in [0] if r == 1 else range(3):
            for k in range(3):
                yield r + 14 * k, (j + k) % 3


EXPECTED = {
    (1, 0): (5728, 57, 3, 0, 27, 72, [0, 10]),
    (3, 0): (7008, 37, 66, 43, 72, 24, []),
    (3, 1): (8016, 74, 20, 9, 40, 57, []),
    (3, 2): (5152, 35, 64, 24, 7, 66, [60, 82]),
    (5, 0): (6672, 76, 22, 23, 63, 3, [11, 51]),
    (5, 1): (7296, 62, 8, 18, 78, 41, [7, 66]),
    (5, 2): (5968, 27, 56, 56, 61, 80, [2, 46]),
}


def run():
    assert mul(28, point(P, p), p) == point(S, p)
    assert mul(42, point(P, p), p) is None
    assert all(mul(d, point(P, p), p) for d in (21, 14, 6))
    ell = eloc()
    print("elliptic local slope", ell)
    assert ell == 27
    assert [[red(u, p) for u in outer(r)] for r in (1, 3, 5, 7)] == [
        [0, 62, 38],
        [11, 56, 45],
        [39, 8, 70],
        [19, 19, 53],
    ]
    for (r, j), expected in EXPECTED.items():
        rows = []
        for k in range(3):
            h, omission = r + 14 * k, (j + k) % 3
            n, L, v, w = row(h, omission)
            # Second method with an independent translated group law.
            assert (n, v, w) == cantor.logarithms(h, omission, p)
            rows.append((n, L, *v, *w))
        n, L, a, c, b, d = rows[0]
        assert all(t[:2] == (n, L) for t in rows)
        assert all((u - 2 * v + w) % p == 0 for u, v, w in zip(*rows))
        _, _, A, C, B, D = [(y - x) % p for x, y in zip(*rows[:2])]
        u = (a * d - b * c) % p
        v = (a * D + A * d - c * B - b * C) % p
        w = (A * D - B * C) % p
        roots = [k for k in range(p) if not (u + v * k + w * k * k) % p]
        assert (n, L, (L - 2 * ell) % p, u, v, w, roots) == expected
        print("r j", r, j, "N local combined det[0,1,2] exceptions", *expected)
        print("columns at k=0 and increments", (a, c), (b, d), (A, C), (B, D))
    for r in (3, 5):
        assert (
            min(sum(k not in EXPECTED[r, j][-1] for j in range(3)) for k in range(p))
            >= 2
        )
    assert (0 - 27 + 72) % p == 45


if __name__ == "__main__":
    if len(sys.argv) > 1:
        source = Path(sys.argv[1])
        computed = {f"{h}-{j}": forms(h, j, source) for h, j in cases()}
        assert computed == tables
    run()
