"""Recompute the image minors without using SageMath.

Rows are bit masks, with the first function in the least significant bit.
For each support choose independent rows, then independent columns. The
printed square matrix has the stated left inverse. Compare the Lean input.
"""

from fractions import Fraction as Q
import hashlib
import json
import pathlib
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Enable assertion checks.")

a, d, b, zero = Q(-55, 36), Q(-27, 20), Q(5, 9), Q(0)


def F(x):
    return (x + 2673) * (x - 972) * (x - 1100)


def add(P, Q, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x, y = P
    z, w = Q
    if x == z and (y + w) % p == 0:
        return None
    if x == z:
        ss = (3 * x * x + 1202 * x - 4469256) * pow(2 * y, -1, p) % p
    else:
        ss = (w - y) * pow(z - x, -1, p) % p
    m = (ss**2 - 601 - x - z) % p
    n = (ss * (x - m) - y) % p
    assert (F(m) - n * n) % p == 0
    return (m, n)


def chi(r, p):
    c = pow(r, (p - 1) // 2, p)
    return c if c <= 1 else -1


fields = [(105, 33), (-14, -11), (-6, 15)]
ps0 = {
    "01": [97, 103, 131, 157],
    "23": [97, 101, 107, 131, 157],
    "02": [23, 59, 157],
    "13": [113, 137, 157, 397, 449],
    "03": [127, 131, 179, 491, 557, 659],
    "12": [59, 103, 127],
}
bases = [pathlib.Path(__file__).parent / "data" / f"test{j}.json" for j in (1, 2, 3)]
ts = (a, d, b, zero)


@lru_cache(None)
def red(x, p):
    x = Q(x)
    return x.numerator * pow(x.denominator, -1, p) % p


def evalp(coeff, x, p):
    v = 0
    for q in reversed(coeff):
        v = (v * x + q) % p
    return v


def rank(rows):
    basis = {}
    for v in rows:
        while v:
            h = v.bit_length()
            if h in basis:
                v ^= basis[h]
            else:
                basis[h] = v
                break
    return len(basis)


def residual(p, indices):
    assert all(p % d for d in range(2, int(p**0.5) + 1))
    vals = {red(t * 1485, p) for i, t in enumerate(ts) if str(i) not in indices}
    assert len({red(t * 1485, p) for t in ts}) == 4
    assert all(F(red(t * 1485, p)) % p for t in ts)
    P = (0, 53460 % p)
    roots = {}
    for y in range(p):
        roots.setdefault(y * y % p, []).append(y)
    for x in range(p):
        for y in roots.get(F(x) % p, []):
            W = add((x, y), (x, y), p)
            D = add(P, add(W, W, p), p)
            if D and D[0] in vals:
                yield (x, y)


def calc(j, path):
    m, n = fields[j - 1]
    data = json.loads(path.read_text())
    print("sha", hashlib.sha256(path.read_bytes()).hexdigest())
    for key, fn in data.items():
        rows = []
        for p in ps0[key]:
            assert chi(m, p) == chi(n, p) == 1
            rts = [x for x in range(p) if ((x * x - m - n) ** 2 - 4 * m * n) % p == 0]
            assert len(rts) == 4
            points = list(residual(p, key))
            for z in rts:
                ff = [
                    [
                        [evalp([red(v, p) for v in coeff], z, p) for coeff in xpoly]
                        for xpoly in f
                    ]
                    for f in fn
                ]
                rr = []
                for x, y in points:
                    vals = [(evalp(A, x, p) + y * evalp(B, x, p)) % p for A, B in ff]
                    if any(w == 0 for w in vals):
                        continue
                    rr.append(sum((chi(v, p) == -1) << k for k, v in enumerate(vals)))
                if not rr:
                    continue
                r = rank(rows)
                rows.extend(a ^ rr[0] for a in rr[1:])
                if rank(rows) > r:
                    print(p, z, len(points), len(rr), rank(rows))
        print(
            "key",
            key,
            "witnesses",
            len(fn),
            "F2 rank",
            rank(rows),
            "remaining",
            len(fn) - rank(rows),
        )
        assert len(fn) - rank(rows) == (2 if "0" in key else 3)
        yield key, minor(rows, len(fn))


def select(rows):
    a = []
    for row in rows:
        if rank(a + [row]) > len(a):
            a.append(row)
    return a


def inverse(A):
    L = [(a, 1 << i) for i, a in enumerate(A)]
    for i in range(len(A)):
        k = next(j for j in range(i, len(A)) if L[j][0] >> i & 1)
        L[i], L[k] = L[k], L[i]
        e, f = L[i]
        for j, (a, b) in enumerate(L):
            if j != i and a >> i & 1:
                L[j] = (a ^ e, b ^ f)
    assert [a for a, _ in L] == [1 << i for i in range(len(A))]
    return [b for _, b in L]


def minor(rows, width):
    basis = select(rows)
    A = select(
        [sum(((x >> j) & 1) << i for i, x in enumerate(basis)) for j in range(width)]
    )
    assert len(A) == len(basis)
    return A, inverse(A)


def declarations():
    out = []
    for j, path in enumerate(bases, 1):
        for label, (A, B) in calc(j, path):
            out.append(f"  ({len(A)}, {A}, {B}) -- {label}")
    return (
        "def minors : List (Nat × List Nat × List Nat) := [\n"
        + "\n".join(
            line.replace(") --", "), --") if i < 5 else line
            for i, line in enumerate(out)
        )
        + "\n]"
    )


if __name__ == "__main__":
    data = declarations()
    assert data in pathlib.Path(__file__).with_name("Minors.lean").read_text()
    print("All six minors and inverses match the Lean data.")
