"""Verify the 54 parity obstructions and the four positive examples, over Q.

The checker needs no arithmetic package. It uses nearest roots locally.
The search that produced cover.csv used subdivision into residue discs instead.
"""

import csv
from collections import Counter
from itertools import product
from math import gcd, isqrt, lcm, prod
from pathlib import Path

from input_row import A, Q, choose, root, square
from regular import R

BASE = Path(__file__).resolve().parent


def point(i):
    assert i in "123456"
    return A[int(i) - 1]


def remove(a, primes):
    assert a
    a = abs(a)
    for p in primes:
        while a % p == 0:
            a //= p
    assert a == 1


def prime_set():
    # Complete factorization of each p-1 and a unit of order p-1.
    known = {p for p in range(2, 5000) if all(p % j for j in range(2, isqrt(p) + 1))}
    for row in csv.DictReader((BASE / "lucas.csv").read_text().splitlines()):
        p = int(row["prime"])
        a = int(row["base"])
        qs = set(map(int, row["factors_of_predecessor"].split()))
        assert p >= 5000 and p not in known and qs <= known
        remove(p - 1, qs)
        assert pow(a, p - 1, p) == 1
        for q in qs:
            assert (p - 1) % q == 0 and gcd(pow(a, (p - 1) // q, p) - 1, p) == 1
        known.add(p)
    return known


def parameters(t, d):
    # The first three cubics come from the three products of the triple.
    # The fourth uses a square of the sum or difference of the two new roots.
    T = tuple(map(point, t))
    d = point(d)
    R0 = [a * b for a, b in choose(T, 2)]
    s, h, k = sum(T), sum(R0), prod(T)
    H = [root(1 + r) for r in R0]
    n = 1 + sum(a * b for a, b in choose(H, 2))

    def uvw(m):
        return (
            (m - n) ** 2,
            2 * (m * n * (m + n + 2 * h) + k * s * (m + n) + 2 * k * k),
            (m * n - k * s) ** 2 - 4 * k * k * (m + n + h),
        )

    def g(m):
        u, v, w = uvw(m)
        return k * k * u + k * d * v + d * d * w

    a = k + d * n
    c = g(0)
    b = g(1) - c - a * a
    assert a and b * b != 4 * a * a * c and g(-1) == a * a - b + c
    Z = [b / (2 * a)]
    cubics = []
    for r in R0:
        q = root(g(-r))
        j = len(Z)
        Z.extend([a * r + q, a * r - q])
        cubics.append((-r * (n + r) / (2 * a), (0, j, j + 1)))
    assert len(set(Z)) == 7

    def fourth(z):
        den = 2 * a * z - b
        m = (c - z * z) / den
        w = z + a * m
        assert w * w == g(m)
        u, v, _ = uvw(m)
        return k * den * den * (2 * k * u + d * v + 2 * (m - n) * w)

    zeros = tuple(i for i in range(1, 7) if fourth(Z[i]) == 0)
    assert sorted((i - 1) // 2 for i in zeros) == [0, 1, 2]

    # Degree <= 4 after clearing denominators. Five samples prove the identity.
    def poly(z):
        return prod(z - Z[i] for i in zeros)

    places = [Q(j) for j in range(12) if j not in Z][:5]
    assert len(places) == 5
    coeff = fourth(places[0]) / poly(places[0])
    assert all(fourth(z) == coeff * poly(z) for z in places)
    cubics.append((coeff, zeros))
    # z=Z[0]+scale*t gives seven distinct integral roots.
    L = lcm(*(x.denominator for x in Z))
    v = [int((z - Z[0]) * L) for z in Z]
    scale = Q(gcd(*v), L)
    r = [(z - Z[0]) / scale for z in Z]
    assert all(x.denominator == 1 for x in r)
    assert all(q and len(I) == 3 for q, I in cubics)
    return list(map(int, r)), [(q * scale**3, I) for q, I in cubics]


def valuation(a, p):
    assert a and p >= 2
    v = 0
    while a % p == 0:
        v += 1
        a //= p
    return v


def unit(a, p):
    if p == 2:
        return {1: 0, 3: 2, 5: 4, 7: 6}[a % 8]
    r = pow(a, (p - 1) // 2, p)
    assert r in (1, p - 1)
    return 0 if r == 1 else 2


def char(a, p):
    assert a
    if p == -1:
        return int(a < 0)
    y = a.numerator * a.denominator
    e = valuation(y, p)
    return unit(y // p**e, p) ^ (e & 1)


def patterns(R, p):
    if p == -1:
        for x in [min(R) - 1, *R]:
            yield tuple(int(r > x) for r in R)
        return
    # Pick a closest root h. Then e=ord_p(t-h) is maximal.
    for h in R:
        V = [valuation(h - r, p) if r != h else None for r in R]
        depth = max(v for v in V if v is not None)
        if p == 2:
            for e in range(-4, depth + 5):
                for w in (1, 3, 5, 7):
                    vals = []
                    for v, r in zip(V, R):
                        j = e if v is None else min(e, v)
                        a = 0 if v is None else (h - r) // 2**v * 2 ** (v - j)
                        z = a + w * 2 ** (e - j)
                        if not z % 2:
                            break  # A nearer root exists.
                        vals.append((j & 1) ^ unit(z, p))
                    if len(vals) == 7:
                        yield tuple(vals)
            continue
        for e in range(-2, depth + 3):
            # For large odd p we may retain both unit signs at a tie.
            first = [
                None if v is None or v >= e else char(h - r, p) for r, v in zip(R, V)
            ]
            shifts = [
                0 if v is None or v > e else (h - r) // p**e % p if v == e else None
                for r, v in zip(R, V)
            ]
            kinds = sorted({z for z in shifts if z is not None})
            if len(kinds) == 1 or p >= 5000:
                choices = product((0, 2), repeat=len(kinds))
            else:
                choices = set()
                for w in range(1, p):
                    if any((w + z) % p == 0 for z in kinds):
                        continue
                    choices.add(tuple(unit(w + z, p) for z in kinds))
                    if len(choices) == 2 ** len(kinds):
                        break
            for y in choices:
                bits = {z: bit ^ (e & 1) for z, bit in zip(kinds, y)}
                yield tuple(
                    bits[z] if z is not None else f for z, f in zip(shifts, first)
                )


def bits(p):
    return 1 if p == -1 else 3 if p == 2 else 2


def check_law(R, eqs, p, mask, value):
    b = bits(p)
    assert 0 <= mask < 1 << (7 * b) and value in (0, 1)
    eqs = [(char(c, p), I) for c, I in eqs]
    feasible = 0
    for z in set(patterns(R, p)):
        if any(z[i] ^ z[j] ^ z[k] != v for v, (i, j, k) in eqs):
            continue
        feasible += 1
        code = sum(x << (j * b) for j, x in enumerate(z))
        assert (code & mask).bit_count() % 2 == value, (p, mask, value, z)
    if not mask:
        assert not feasible and value
    return feasible


def verify(row, known):
    t, d = row["triple"], row["anchor"]
    R, eqs = parameters(t, d)
    primes = set(map(int, row["bad_primes"].split()))
    assert 2 in primes and primes <= known
    for x, y in choose(R, 2):
        remove(x - y, primes)
    for c, I in eqs:
        remove(c.numerator * c.denominator, primes)
    laws = []
    for pair in row["identities"].split():
        left, right = pair.split("=")
        p = int(left)
        assert p in known or p == -1
        m, z = right.split(".")
        mask, value = int(m, 16), int(z)
        check_law(R, eqs, p, mask, value)
        laws.append((p, mask, value))
    assert len({p for p, m, c in laws}) == len(laws)
    assert sum(c for p, m, c in laws) % 2 == 1
    # Each global square class on the seven factors must evaluate to zero.
    for q in primes | {-1}:
        answer = 0
        for p, m, c in laws:
            b = bits(p)
            a = char(q, p)
            for i in range(7):
                answer ^= (((a << (i * b)) & m).bit_count() % 2) << i
        assert not answer
    return len(laws)


def main():
    known = prime_set()
    allmarks = {
        ("".join(t), d) for t in choose("123456", 3) for d in "123456" if d not in t
    }
    tests = {}
    for row in csv.DictReader((BASE / "cover.csv").read_text().splitlines()):
        td = (row["triple"], row["anchor"])
        assert td in allmarks and td not in tests
        tests[td] = verify(row, known)
    assert len(tests) == 54
    assert {td for td, n in tests.items() if n == 1} == {
        ("125", "4"),
        ("126", "5"),
        ("136", "5"),
    }
    assert tests["146", "2"] == 30
    y = Q(-171988, 263835)
    examples = {
        ("234", "1"): "5",
        ("235", "1"): "4",
        ("245", "1"): "3",
        ("345", "1"): "2",
    }
    limit = {("135", "2"), ("135", "4")}
    assert allmarks - set(tests) == set(examples) | limit
    for t, d in allmarks - set(tests):
        T = tuple(map(point, t))
        x = point(examples[t, d]) if (t, d) in examples else Q(0)
        U = T + (point(d), x, y)
        assert len(set(U)) == 6 and ((0 in U) == ((t, d) in limit))
        assert all(square(1 + v * w) for v, w in choose(U, 2))
        assert R(T + (x, y)) == 0
    inside = lambda td: "".join(sorted("".join(td)))
    counts = Counter(map(inside, tests))
    bad = {j for j, n in counts.items() if n == 4}
    yes = set(map(inside, examples))
    assert len(bad) == 11 and yes == {"1234", "1235", "1245", "1345"}
    assert not bad & yes and len(bad | yes) == 15
    print("54 parity obstructions, 4 nonzero witnesses and 2 zero-boundary controls.")
    print("Excluded quadruples:", *sorted(bad))
    print("Admitting quadruples:", *sorted(yes))


if __name__ == "__main__":
    main()
