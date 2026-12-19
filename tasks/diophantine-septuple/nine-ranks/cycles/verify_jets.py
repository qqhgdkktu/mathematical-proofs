"""Finite tests of the Taylor coefficient ranks used in the local bound.

Uses normalized inverse square root series in split residue fields, with the
full quartic and the local parameter at each branch residue. No elliptic
logarithms or rank calculations are implemented.
"""

from collections import Counter
from itertools import combinations, product

if not __debug__:
    raise RuntimeError("Enable assertion checks")


def multiply(a, b, p):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if not x:
            continue
        for j, y in enumerate(b):
            c[i + j] = (c[i + j] + x * y) % p
    return c


def shift(a, constant, p):
    return [(a[0] - constant) % p] + a[1:]


def invsqrt(poly, p, n):
    # For B=A^(-1/2), 2AB'+A'B=0. Normalize B(0)=1.
    assert poly[0] % p
    b = [1]
    for j in range(1, n):
        s = sum(
            (2 * j - i) * poly[i] * b[j - i] for i in range(1, min(j + 1, len(poly)))
        )
        b.append(-s * pow(2 * j * poly[0], -1, p) % p)
    return b


def rank(rows, p):
    basis = {}
    for row in rows:
        a = list(row)
        for i in range(len(a)):
            v = a[i]
            if v % p == 0:
                continue
            if i in basis:
                a = [(x - v * y) % p for x, y in zip(a, basis[i])]
            else:
                basis[i] = [x * pow(v, -1, p) % p for x in a]
                break
    return len(basis)


def test(p, r, s, g, v):
    e, f = r * r % p, s * s % p
    h = None if v is None else v * v % p
    exceptional = h is not None and h * h % p == e * f % p
    kind = {None: "infinity", e: "e", f: "f", g: "g"}.get(h, "ordinary")
    ramified = kind in ("e", "f", "g")
    if ramified:
        values = [v]
        # Expand v(t)^2=h+(1-h)t^2, through degree 10.
        for j in range(1, 11):
            a = (1 - h) if j == 2 else 0
            values.append(
                (a - sum(values[i] * values[j - i] for i in range(1, j)))
                * pow(2 * v, -1, p)
                % p
            )
        dv = [i * values[i] % p for i in range(1, len(values))]
    else:
        values = [v, 1]
    rows = []
    for R, S in product((r, -r), (s, -s)):
        if v is None:
            cols = ([1, -R], [1, -S], [1, 0, -g])
        else:
            cols = (
                shift(values, R, p),
                shift(values, S, p),
                shift(multiply(values, values, p), g, p),
            )
        poly = multiply(multiply(cols[0], cols[1], p), cols[2], p)
        if ramified:
            order = 0 if poly[0] else 2
            assert not any(poly[:order]) and poly[order]
            inv = invsqrt(poly[order:], p, 9)
            row = multiply(dv[order // 2 :], inv, p)[:9]
        else:
            row = invsqrt(poly, p, 5)
        rows.append(row)
    indexes = [0, 1, 2, 4 if exceptional else 3]
    if kind == "g":
        indexes = [2 * i for i in indexes]
    for j, i in enumerate(indexes, 1):
        assert rank([row[: i + 1] for row in rows], p) == j, (p, r, s, g, v, j, i, rows)
    if exceptional:
        assert rank([row[: indexes[-1]] for row in rows], p) == 3
    return kind, exceptional


def main():
    counts = Counter()
    for p in (11, 13, 17, 19, 23):
        for r, s in combinations(range(2, (p + 1) // 2), 2):
            for g in range(2, p):
                if g in (r * r % p, s * s % p):
                    continue
                for v in [None] + list(range(p)):
                    counts[test(p, r, s, g, v)] += 1
    assert all(counts[k, False] > 0 for k in ("ordinary", "infinity", "e", "f", "g"))
    assert counts["ordinary", True] > 0 and counts["g", True] > 0
    print("Residue tests", sum(counts.values()))
    print("Type, exceptional, number of tests")
    for key in sorted(counts):
        print(*key, counts[key])


if __name__ == "__main__":
    main()
