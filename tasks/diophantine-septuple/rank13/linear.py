"""Pure Python restriction and rank certificate."""

import json
from pathlib import Path

base = Path(__file__).resolve().parent
e = base.parent / "quartic13" / "experiment"
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def packed(row):
    assert set(row) <= {0, 1}
    return sum(x << j for j, x in enumerate(row))


def matrix_sum(blocks, r, c):
    vec = [0] * r
    seen = set()
    for p, k, _, rows in blocks:
        assert len(rows) == r and all(len(row) >= c for row in rows)
        assert (p, k) not in seen
        seen.add((p, k))
        vec = [v ^ packed(row[:c]) for v, row in zip(vec, rows)]
    return vec


def null(m, n):
    w = m[:]
    pivot = {}
    for j in range(n):
        pos = next((k for k in range(len(pivot), len(w)) if w[k] >> j & 1), None)
        if pos is None:
            continue
        row = len(pivot)
        pivot[j] = row
        w[row], w[pos] = w[pos], w[row]
        for k in range(len(w)):
            if k != row and w[k] >> j & 1:
                w[k] ^= w[row]
    assert not any(w[len(pivot) :])
    base = [
        (1 << j) + sum((1 << p) for p, r in pivot.items() if w[r] >> j & 1)
        for j in range(n)
        if j not in pivot
    ]
    assert all((u & v).bit_count() % 2 == 0 for u in m for v in base)
    return base


def transpose(w, n):
    return [packed([(x >> i) & 1 for x in w]) for i in range(n)]


def rref(a):
    rows = a[:]
    i = 0
    for j in range(27):
        t = next((k for k in range(i, len(rows)) if rows[k] >> j & 1), None)
        if t is None:
            continue
        rows[i], rows[t] = rows[t], rows[i]
        for k in range(len(rows)):
            if k != i and rows[k] >> j & 1:
                rows[k] ^= rows[i]
        i += 1
    assert len(rows) == i
    return rows


M, N = [
    matrix_sum(json.loads((e / f"side{side}.json").read_text())["places"], n, n)
    for side, n in [(0, 27), (1, 20)]
]
assert (
    not any(N)
    and M == transpose(M, 27)
    and all(not (x >> i & 1) for i, x in enumerate(M))
)
U = rref(null(M, 27))
assert len(U) == 23
Y = matrix_sum(json.loads((base / "data" / "out2.json").read_text()), 20, 27)
Z = [packed([(v & u).bit_count() % 2 for u in U]) for v in Y]
assert not null(transpose(Y, 27), 20)
assert not null([x & ((1 << 18) - 1) for x in Z[:18]], 18)
L = null(transpose(Z, 23), 20)
R = null(Y + M, 27)
assert len(L) == 2 and len(R) == 5
print(
    "dim kernel, rank theta1, rank full array, rank restricted, left, right, bound",
    len(U),
    27 - len(U),
    20,
    20 - len(L),
    len(L),
    len(R),
    len(L) + len(R) - 2,
)
print("U", U)
print("restricted", Z)
minor = [x & ((1 << 18) - 1) for x in Z[:18]]
assert ("def minor : List Nat := " + str(minor)) in (
    base / "Minor.lean"
).read_text().splitlines()
print("minor18", minor)
print("left", L, "right", R)
