"""Recompute the midpoint certificates from labelled rational anchors."""

import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

from input_row import A, Q, choose, gcd, isqrt, root, square

BASE = Path(__file__).resolve().parent


def point(i):
    assert i in "123456"
    return A[int(i) - 1]


def data(T):
    a, b, c = T
    return a + b + c, a * b + a * c + b * c, a * b * c


def curve(T, t):
    return (t + T[0] * T[1]) * (t + T[0] * T[2]) * (t + T[1] * T[2])


def H(T, t):
    s, h, k = data(T)
    return (t * t - k * s) ** 2 - 4 * k * k * (2 * t + h)


def half(T, shift):
    if shift == "O":
        n = Q(0)
    else:
        assert shift == "S"
        u, v, w = [root(1 + a * b) for a, b in choose(T, 2)]
        n = 1 + u * v + u * w + v * w
        assert H(T, n) == 4 * curve(T, n)
    assert curve(T, n) and square(curve(T, n))
    return n


def forms(T, d, n, m):
    s, h, k = data(T)
    U = (m - n) ** 2
    V = 2 * (m * n * (m + n + 2 * h) + k * s * (m + n) + 2 * k * k)
    W = (m * n - k * s) ** 2 - 4 * k * k * (m + n + h)
    assert V * V - 4 * W * U == 16 * curve(T, m) * curve(T, n)
    return k * k * U + W, k * k * U + k * d * V + d * d * W


def coefficients(index, d, shift, pair):
    T = tuple(map(point, index))
    assert len(set(index + d)) == 4 and len(set(pair)) == 2 and set(pair) <= set(index)
    d = point(d)
    n = half(T, shift)
    r = point(pair[0]) * point(pair[1])
    C = r * (n + r)

    def g(t):
        return forms(T, d, n, t - r)[1]

    c = g(0)
    b = (g(1) - g(-1)) / 2
    a = g(1) - b - c
    assert a * C * c != 0 and g(7) == 49 * a + 7 * b + c
    _, _, k = data(T)
    assert a == (k + n * d) ** 2
    assert b * b - 4 * a * c == 16 * k * k * curve(T, n) * d * (d - T[0]) * (
        d - T[1]
    ) * (d - T[2])
    return C * b, C * C * a * c


def small_prime_orders(a, b):
    # For p>=5 the kernel of good reduction has no rational torsion over Q_p.
    # We also check the individual gcd away from a possible residue characteristic.
    assert square(Q(b)) and not square(Q(a * a - 4 * b))
    assert all(not square(a + 2 * s * root(Q(b))) for s in (-1, 1))
    obs = []
    for p in range(5, 500, 2):
        if (
            any(p % v == 0 for v in range(2, isqrt(p) + 1))
            or b * (a * a - 4 * b) % p == 0
        ):
            continue
        sq = Counter(i * i % p for i in range(p))
        size = 1 + sum(sq[(x * (x * x + a * x + b)) % p] for x in range(p))
        obs.append((p, size))
        if gcd(*(y for _, y in obs)) == 4 and all(
            any(y % q for p, y in obs if p != q) for q, _ in obs
        ):
            return obs
    raise AssertionError("Need more reductions")


def check(proof=False):
    if proof:
        from cypari2 import Pari

        pari = Pari(100000000)
        pari.default("nbthreads", 1)
        pari.setrand(20261223)
    seen = set()
    buckets = defaultdict(set)
    counts = Counter()
    log = []
    for row in csv.DictReader((BASE / "quotients.csv").read_text().splitlines()):
        t, d, shift, pair = [row[k] for k in ("triple", "anchor", "shift", "edge")]
        assert (t, d, shift, pair) not in seen
        seen.add((t, d, shift, pair))
        A0, B0 = coefficients(t, d, shift, pair)
        a, b = int(row["A"]), int(row["B"])
        assert (
            a * b * (a * a - 4 * b) != 0 and square(A0 / a) and B0 == (A0 / a) ** 2 * b
        )
        obs = small_prime_orders(a, b)
        if proof:
            E = pari.ellinit([0, a, 0, b, 0]).ellminimalmodel()[0]
            rr = E.ellrank(0)
            assert int(rr[0]) == int(rr[1]) == 0 and int(E.elltors()[0]) == 2, (
                t,
                d,
                shift,
                pair,
                rr,
            )
            log.append(
                (t, d, shift, pair, "0", "0", "2", " ".join(f"{p}/{y}" for p, y in obs))
            )
        counts[shift] += 1
        buckets["".join(sorted(t + d)), shift].add(t)
    witnesses = {
        tuple(r[k] for k in ("triple", "anchor", "shift", "edges"))
        for r in csv.DictReader((BASE / "witnesses.csv").read_text().splitlines())
    }
    assert seen <= witnesses
    assert counts == {"S": 36, "O": 29}, counts
    for s, want in [("S", 31), ("O", 26)]:
        assert sum(len(v) for (a, j), v in buckets.items() if j == s) == want
    assert {a for (a, j), v in buckets.items() if j == "S" and len(v) == 4} == {
        "1236",
        "2346",
    }
    assert not any(len(v) == 4 for (a, j), v in buckets.items() if j == "O")
    if proof:
        print("triple,anchor,shift,edge,rank_lower,rank_upper,torsion,reductions")
        for r in log:
            print(*r, sep=",")
    else:
        print(
            "65 quotient equations and independent torsion bounds checked. Rank requires --pari."
        )


if __name__ == "__main__":
    check("--pari" in sys.argv)
