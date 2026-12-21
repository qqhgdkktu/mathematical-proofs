"""Small regression, including cases with negative parity and unbalanced ranks."""

import csv
import sys
from collections import Counter
from math import isqrt

from descent import data, dims, factors, gcd, val


def primes_one_mod_four(bound):
    sieve = bytearray([1]) * (bound + 1)
    sieve[:2] = bytes(2)
    for i in range(2, isqrt(bound) + 1):
        if sieve[i]:
            for j in range(i * i, bound + 1, i):
                sieve[j] = 0
    return {i for i in range(5, bound + 1, 4) if sieve[i]}


def run(bound, output):
    table = Counter()
    seen = set()
    rows = []
    for m in range(2, 1 + isqrt(bound)):
        for n in range(1, m):
            if m * m + n * n > bound:
                break
            if (m + n) % 2 == 0 or gcd(m, n) != 1:
                continue
            u, v, w, L, H = data(m, n)
            if factors(w) != (w,):
                continue
            assert w not in seen and u * u + v * v == w * w and gcd(u, v) == 1
            seen.add(w)
            s = val(v, 2)
            a, b, c, d = dims(m, n, indices=(0, 1, 2, 3))
            assert a == d + (s >= 3), (m, n, a, d)
            table["prime"] += 1
            table["prime_s2"] += int(s == 2)
            if a != 2:
                continue
            r = len(factors(u)) + len(factors(v)) - 1
            i, j = [sum(p % 8 == 1 for p in factors(z)) for z in (H, L)]
            assert s == 2 and i + j <= r - 1 and b == r + 1 - i and c == r + 1 - j, (
                m,
                n,
                b,
                c,
                r,
                i,
                j,
            )
            assert (b == c == 2) == (w == 5)
            rows.append((w, u, v, m, n, a, d, b, c))
            table["minimal"] += 1
            table["both"] += int(b == c == 2)
            table["one_or_both"] += int(min(b, c) == 2)
            table["no_sign"] += int(min(b, c) > 2)
            table["max_r"] = max(table["max_r"], r)
            table["max_ab"] = max(table["max_ab"], i + j)
    assert seen == primes_one_mod_four(bound)
    if bound == 100000:
        assert (len(seen), len(rows), table["both"], table["no_sign"]) == (
            4783,
            510,
            1,
            508,
        )
    print(bound, table)
    out = csv.writer(output, lineterminator="\n")
    out.writerow(["w", "u", "v", "m", "n", "sel_Q", "sel_CD", "sel_plus", "sel_minus"])
    out.writerows(sorted(rows))


if __name__ == "__main__":
    with open(sys.argv[2], "w", newline="") as f:
        run(int(sys.argv[1]), f)
