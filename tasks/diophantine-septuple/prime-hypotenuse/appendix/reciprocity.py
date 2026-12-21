"""Appendix F. Prime hypotenuse w, v exactly divisible by four.

Compute three forms on a common space. The result gives one exact Selmer
dimension and two upper bounds on ranks. Inputs to forms() are assumed to
be a primitive Pythagorean triple in the stated range with known prime
factorizations of u, v and both signed differences.
"""
import csv
import sys
import json
from collections import Counter
from math import gcd, prod
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent))
from descent import bits, dims, factors, rank, val  # noqa: E402
from certificate import prime_check, factors as read_factors  # noqa: E402

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def chi(a, p):
    b = pow(a % p, (p - 1) // 2, p)
    assert b in (1, p - 1)
    return int(b != 1)


def kernel(rows, width):
    """Return a basis of the common kernel of the bit rows."""
    basis = [1 << i for i in range(width)]
    for row in rows:
        pivot = next((x for x in basis if (x & row).bit_count() & 1), 0)
        if pivot:
            basis = [x ^ pivot if (x & row).bit_count() & 1 else x
                     for x in basis if x != pivot]
    assert len(basis) == width - rank(rows)
    return basis


def restrict_nullity(matrix, columns):
    basis = kernel(columns, len(matrix))
    reduced = []
    for x in basis:
        image = 0
        for i, row in enumerate(matrix):
            if x >> i & 1:
                image ^= row
        reduced.append(bits((y & image).bit_count() & 1 for y in basis))
    return len(basis) - rank(reduced)


def forms(u, v, w, legs, diffs):
    """D has basis -1 and p times 2^chi_w(p) for each odd leg prime p."""
    assert u*u+v*v == w*w and v % 8 == 4 and w % 8 == 5 and gcd(u, v) == 1
    D = [-1] + [p << chi(p, w) for p in legs]
    assert all(chi(a, w) == 0 for a in D)
    width = len(D)
    sig = bits(a < 0 for a in D)
    delta = bits(a % 2 == 0 for a in D)
    eps = bits((a if a % 2 else a//2) % 4 == 3 for a in D)
    other = bits([0] + [val(u*v, p) % 2 for p in legs])
    assert sig == 1 and other != 0
    restricted = []
    signed_dims = []
    matrices = []
    constraints = []
    for diff, qs in zip((v-u, v+u), diffs):
        h = diff if diff % 8 == 1 else -diff
        assert h % 8 == 1
        rows = [0]*width
        cols = []

        def tensor(x, y):
            for i in range(width):
                if x >> i & 1:
                    rows[i] ^= y

        tensor(delta, eps)
        tensor(eps, delta)
        tensor(delta, delta)
        if h < 0:
            tensor(sig, sig)
        for i, p in enumerate(legs, 1):
            if (w+h) % p != 0:
                continue
            unit = bits(chi(a // p if a % p == 0 else a, p) for a in D)
            tensor(1 << i, unit)
            tensor(unit, 1 << i)
            if p % 4 == 3:
                tensor(1 << i, 1 << i)
        for q in qs:
            assert q % 8 in (1, 7) and h % q == 0
            c = bits(chi(a, q) for a in D)
            if q % 8 == 1:
                cols.append(c)
            if val(h, q) % 2:
                tensor(c, c)
        assert all(not (x >> i & 1) for i, x in enumerate(rows)), (u,v,w,h,D,cols,rows)
        for tor in (sig, other):
            assert all((tor & c).bit_count() % 2 == 0 for c in cols)
            image = bits((row & tor).bit_count() % 2 for row in rows)
            assert rank(cols + [image]) == rank(cols)
        matrices.append(rows)
        constraints += cols
        defect = len(cols) - rank(cols)
        signed_dims.append(width - rank(cols) + defect)
        restricted.append(restrict_nullity(rows, cols) + defect - 2)
    total = [x ^ y for x, y in zip(*matrices)]
    d4 = restrict_nullity(total, constraints) + len(constraints) - rank(constraints)
    assert d4 >= 2 and min(restricted) >= 0
    return (d4, *restricted, *signed_dims)


def small():
    counts = Counter()
    with (ROOT.parent / "joint.csv").open() as f:
        joint = {int(r['w']) for r in csv.DictReader(f)}
    with (ROOT.parent / "catalogue.csv").open() as f:
        catalogue = {int(r['w']) for r in csv.DictReader(f)}
    found = set()
    for m in range(2, 317):
        for n in range(1, m):
            u, v, w = m*m-n*n, 2*m*n, m*m+n*n
            if v % 8 != 4 or w > 100_000 or gcd(u, v) != 1 or factors(w) != (w,):
                continue
            legs = sorted(set(factors(u)+factors(v)) - {2})
            diffs = [factors(v-u), factors(v+u)]
            d, rp, rm, dp, dm = forms(u, v, w, legs, diffs)
            a, b, c = dims(m, n, indices=(0, 1, 2))
            assert d == a and (d == 2) == (w in catalogue), (u, v, w, a, d)
            assert (dp, dm) == (b, c), (u, v, w, dp, dm, b, c)
            assert rp <= b-2 and rm <= c-2 and (rp-b) % 2 == (rm-c) % 2 == 0
            counts["checked"] += 1
            if d == 2:
                counts["minimal"] += 1
                if rp == rm == 0:
                    counts["joint"] += 1
                    found.add(w)
    assert counts == dict(checked=2399, minimal=510, joint=28)
    assert found == catalogue & joint
    print("Small hypotenuses:", counts)


def line():
    prime = prime_check(json.loads((ROOT / "primes.json").read_text()))
    with (ROOT / "joint-line.csv").open() as f:
        rows = list(csv.DictReader(f))
    with (ROOT / "examples.csv").open() as f:
        subset = list(csv.DictReader(f))
    assert all(r in rows for r in subset)
    profile = Counter()
    seen = set()
    for r in rows:
        k, P, Q, R, w = [int(r[x]) for x in ("k", "P", "Q", "R", "w")]
        assert k not in seen and 0 <= k < 4_000_000
        seen.add(k)
        m = 58 + 8400 * k
        n = m - 3
        assert (2*P, 5*Q, R, w) == (m, n, m+n, m*m+n*n)
        js = read_factors(r["J_factors"])
        ks = read_factors(r["K_factors"])
        assert 7 * prod(js) == 2*n*n-9 and prod(ks) == 2*m*m-9
        assert all(prime(p) for p in (P, Q, R, w, 3, 5, 7) + js + ks)
        diffs = [sorted(set(js) | {7}), sorted(set(ks))]
        got = forms(3*R, 20*P*Q, w, [3, 5, Q, P, R], diffs)
        assert got[:3] == (2, 0, 0)
        profile[sum(p % 8 == 1 for p in set(js+ks))] += 1
    assert len(rows) == 114 and profile == {0: 36, 2: 42, 4: 36}
    print("Line:", len(rows), "certificates by number of split primes", profile)


if __name__ == "__main__":
    small()
    line()
