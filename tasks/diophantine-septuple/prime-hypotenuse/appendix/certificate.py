"""Finite matrices in the simultaneous-rank appendix, with no external library.

Bits run from the leftmost listed generator (low bit) to the rightmost.
All arithmetic is integral. Primality witnesses are checked recursively.
"""

import csv
import json
from collections import Counter
from functools import lru_cache
from math import gcd, prod
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
ROOT = Path(__file__).resolve().parent


def bits(xs):
    return sum(int(bool(x)) << i for i, x in enumerate(xs))


def nullspace(rows, n):
    assert all(0 <= z < 1 << n for z in rows)
    return [x for x in range(1 << n) if all((x & y).bit_count() % 2 == 0 for y in rows)]


def bit(a, p):
    b = pow(a, (p - 1) // 2, p)
    assert 0 < b and b in (1, p - 1)
    return int(b != 1)


def factors(text):
    return tuple(map(int, text.split("*")))


def prime_check(data):
    """Lucas test, using all prime divisors of n-1 and a primitive root."""
    @lru_cache(None)
    def prime(n):
        if n == 2:
            return True
        assert n > 2 and n % 2
        a, fac = data[str(n)]
        assert all(1 < p < n for p in fac) and prod(fac) == n - 1
        assert 1 < a < n and pow(a, n - 1, n) == 1
        for p in set(fac):
            assert prime(p) and pow(a, (n - 1) // p, n) != 1
        return True
    return prime


def symbols(m, n, P, Q, R, S, js, ks, w, prime, flip=False):
    """Calculate the raw E4 constraints and both signed reciprocity matrices."""
    u, v = m * m - n * n, 2 * m * n
    assert 0 < u < v and gcd(u, v) == 1 and w == m * m + n * n
    assert w % 8 == 5 and v % 8 == 4 and u % 8 == 3
    assert 7 * prod(js) == v - u and prod(ks) == v + u
    assert all(q % 8 == 7 for q in js + ks)
    if S is None:
        assert (2 * P, 5 * Q, R, m - n) == (m, n, m + n, 3) and not flip
        assert (m - 58) % 8400 == 0
        U, V = [3, R], [5, Q, P]
        A, lin = [-1, 2, 3, 5, Q, P, R], [P, Q, R]
        D = [-1, 6, 5, Q, P, R]
    else:
        assert (22 * P, 27 * Q, 5 * R, S) == (m, n, m - n, m + n)
        assert (m - 1166) % 192099600 == (n - 621) % 192099600 == 0
        U, V = [5, R, S], [3, 11, Q, P]
        A, lin = [-1, 2, 3, 5, 11, Q, P, R, S], [P, Q, R, S]
        D = [-1, 3, 10, 11, Q, P, 2 * R, 2 * S]
    assert len(set(A)) == len(A) and set(U + V) == set(A[2:])
    assert all(prime(q) for q in A[1:] + [w, 7] + list(js + ks))

    def chi(a, p):
        return bit(a, p) ^ int(flip and p in lin and a in lin)

    def column(q):
        return bits(chi(a, q) for a in A)

    # Count with multiplicity. Equal columns cancel in pairs.
    desc = []
    for fs in (js, ks):
        odd = [z for z, count in Counter(map(column, fs)).items() if count % 2]
        assert len(odd) == 1
        desc.append(odd[0])
    assert desc == ([25, 17] if S is None else [column(67751), column(2422087)])
    F = (7,) + js + ks
    # Writing a square class as a list keeps reciprocal-symbol changes explicit.
    B = [
        ([-1] if a < 0 else []) + ([a] if a in U else [])
        + [q for q in F if chi(a, q)] for a in A
    ] + [[w]]
    rows = [bits(chi(a, w) for a in A),
            bits(prod(fs) % 4 == 3 for fs in B),
            bits(prod(fs) % 8 in (3, 5) for fs in B)]
    for p in A[2:]:
        def condition(a, fs):
            factors = fs + ([a] if p in U else [])
            assert factors.count(p) % 2 == 0
            return sum(chi(z, p) for z in factors if z != p) % 2
        rows.append(bits(condition(a, fs) for a, fs in zip(A + [1], B)))
    assert nullspace(rows, len(A) + 1) == [0, 1, (2 << len(A)) - 2, (2 << len(A)) - 1]

    # Check that D spans precisely the kernel of the w-character.
    db = [bits(a == -1 and d < 0 or a > 1 and d % a == 0 for a in A) for d in D]
    span = {0}
    for b in db:
        span |= {x ^ b for x in span}
    assert sorted(span) == nullspace([rows[0]], len(A)) and len(span) == 2 ** len(D)

    def local_pair(a, b, p):
        if a == b == p:
            return int(p % 4 == 3)
        if p == a or p == b:
            return chi(b if a == p else a, p)
        return 0

    result = []
    for h, hs in ((v - u, (7,) + js), (-v - u, ks)):
        bad = [p for p in A[2:] if (h + w) % p == 0]
        def entry(a, b):
            # Two-adic contribution on elementary generators.
            two = (a == 2 and (b == 2 or b % 4 == 3)) ^ (b == 2 and a % 4 == 3)
            return (int(two) + int(h < 0 and a == b == -1)
                    + sum(local_pair(a, b, p) for p in bad)
                    + sum(chi(a, q) * chi(b, q) for q in hs)) % 2
        raw = [bits(entry(a, b) for b in A) for a in A]
        def restrict(x, y):
            return sum((row & y).bit_count() for i, row in enumerate(raw) if x >> i & 1) % 2
        reduced = [bits(restrict(x, y) for y in db) for x in db]
        assert all(restrict(x, y) == restrict(y, x) for x in db for y in db)
        assert all(restrict(x, x) == 0 for x in db)
        assert len(nullspace(reduced, len(D))) == 4
        result.append(reduced)
    return [rows] + result


def two_adic():
    # The odd-t calculation depends only on w,h,t mod 32. The valuation-three
    # difference determines the odd part of d modulo 4.
    for w in range(5, 32, 8):
        for h in range(1, 32, 8):
            for t in range(1, 32, 4):
                z = [a for a in (t*t - w*w, t*t - h*h) if a % 16 == 8]
                assert len(z) == 1
                # The two differences must have the same square class. The
                # higher valuation cannot be four when the lower is three.
                if (t*t - w*w) % 32 == 16 or (t*t - h*h) % 32 == 16:
                    continue
                e = (z[0] // 8) % 4 == 3
                assert ((t+w)*(t+h)//4 - 3*5**e) % 8 == 0
            for t in range(0, 8, 2):
                assert (t+w)*(t+h) % 8 == 5
            for a in range(1, 8, 2):
                for b in (0, 2, 4, 6):
                    assert (a+b*w)*(a+b*h) % 8 == 1


def main():
    prime = prime_check(json.loads((ROOT / "primes.json").read_text()))
    two_adic()
    expected = [[6, 0, 132, 178, 80, 12, 68, 40],
                [0, 36, 10, 20, 40, 18], [0, 60, 34, 18, 10, 6]]
    with (ROOT / "examples.csv").open() as f:
        rows = list(csv.DictReader(f))
    seen = set()
    allprime = 0
    for row in rows:
        k, P, Q, R, w = [int(row[a]) for a in ["k", "P", "Q", "R", "w"]]
        js, ks = factors(row["J_factors"]), factors(row["K_factors"])
        assert k not in seen and 0 <= k < 4_000_000
        seen.add(k)
        m = 58 + 8400 * k
        assert symbols(m, m - 3, P, Q, R, None, js, ks, w, prime) == expected
        allprime += int(len(js) == len(ks) == 1)
    assert len(seen) == 33 and allprime == 24 and 0 in seen and 2362970 in seen
    print("Line:", len(seen), "certificates,", allprime, "all prime,", len(seen)-allprime, "additional")
    print("Line rows", expected)
    for flip in (False, True):
        got = symbols(1166, 621, 53, 23, 109, 1787, (67751,), (2422087,), 1745197, prime, flip)
        print("Plane, flip", int(flip), got)
        assert got == [
            [394, 0, 904, 424, 966, 384, 260, 264, 798, 766] if flip else
            [394, 0, 904, 424, 966, 384, 132, 136, 894, 670],
            [0, 184, 72, 86, 10, 130, 12, 34] if flip else [0, 184, 72, 86, 106, 18, 156, 66],
            [0, 108, 170, 150, 136, 6, 130, 92] if flip else [0, 108, 170, 150, 40, 86, 34, 12]]
    print("Two-adic checks and all three nullities passed.")


if __name__ == "__main__":
    main()
