"""Pure Python restriction and rank certificate."""

import json
from pathlib import Path

base = Path(__file__).resolve().parent
e = base / "data"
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


def preimages(a, b, n):
    # For A, B with n input coordinates produce a list v_j with A v_j=0, B v_j=e_j.
    rows = a + b
    vals = [0] * len(a) + [1 << i for i in range(len(b))]
    pivot = []
    for j in range(n):
        pos = next((k for k in range(len(pivot), len(rows)) if rows[k] >> j & 1), None)
        if pos is None:
            continue
        i = len(pivot)
        pivot.append(j)
        for t in (rows, vals):
            t[i], t[pos] = t[pos], t[i]
        for k, r in enumerate(rows):
            if k != i and r >> j & 1:
                rows[k] ^= rows[i]
                vals[k] ^= vals[i]
    assert all(not x for x in vals[len(pivot) :])
    pre = [
        sum(((vals[i] >> k) & 1) << j for i, j in enumerate(pivot))
        for k in range(len(b))
    ]
    for k, v in enumerate(pre):
        assert not apply(a, v) and apply(b, v) == 1 << k
    return pre


def apply(a, x):
    return packed([(row & x).bit_count() % 2 for row in a])


def pivots(rows):
    a = {}
    for i, r in enumerate(rows):
        while r:
            j = r.bit_length() - 1
            if j not in a:
                a[j] = r
                yield i
                break
            r ^= a[j]


T = matrix_sum(json.loads((e / "out0.json").read_text()), 32, 32)
N = matrix_sum(json.loads((e / "out2.json").read_text()), 21, 32)
assert T == transpose(T, 32) and all(not (x >> i & 1) for i, x in enumerate(T))
chosen = list(pivots(T))
assert len(chosen) == 8
t8 = transpose([T[i] for i in chosen], 32)
w8 = preimages([], [T[i] for i in chosen], 32)
nt = transpose(N, 32)
w19 = preimages(T, N[:19], 32)
x = [3727293168, 367671276]
assert all(not apply(T + N, t) for t in x)
R = null(T, 32)
Z = [packed([(v & r).bit_count() % 2 for r in R]) for v in N]
rank = len(list(pivots(Z)))
assert (len(R), len(list(pivots(N))), rank) == (24, 20, 19)
print("independent rows of first", chosen)
print("first rank, array rank, restricted rank", len(chosen), 20, rank)
print("mixed kernels", len(N) - rank, len(R) - rank)
print("right inverses checked on 8 and 19 coordinates")
inputs = dict(
    first=T, firstEight=t8, secondTranspose=nt, preEight=w8, preNineteen=w19, classes=x
)
defs = ["def " + name + " : List Nat := " + str(nums) for name, nums in inputs.items()]
lean = (base / "Ranks.lean").read_text().splitlines()
for line in defs:
    assert lean.count(line) == 1
print("Lean inputs match both arrays, both projection masks and the two certificates")
