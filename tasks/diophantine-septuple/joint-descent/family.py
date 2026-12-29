"""A separate proof for the unbounded family in the note, using only small integers."""

from itertools import product, permutations
from math import isqrt, prod

if not __debug__:
    raise RuntimeError("Assertions required")
BASE = (5, 7, 17, 19)


def rot(k, t, j):
    a = 1 - 6 * t * t + t**4
    b = 4 * t * (1 - t * t)
    return (k * a, k * b) if not j else (-k * b, k * a)


def psquare(u, p):
    if not u:
        return False
    v = 0
    while u % p == 0:
        v += 1
        u //= p
    return v % 2 == 0 and (u % 8 == 1 if p == 2 else pow(u, (p - 1) // 2, p) == 1)


def local(p, A, B):
    if p == 2:
        T = range(128)
    else:
        T = (
            list(range(p))
            + [p * p * 2 - 1, p * p * 2 + 1, p * p * p, p**4, 17, 24]
            + [
                p,
                p * p,
                2 * p,
                p + 1,
                p - 1,
                2 * p + 1,
                2 * p - 1,
                3 * p + 1,
                3 * p - 1,
                p * p + 1,
                p * p - 1,
            ]
        )
    L = [
        [(i, a, b) for i in T for a, b in [rot(k, i, j)] if psquare(a, p)]
        for j, k in enumerate([A, B])
    ]
    return next(
        ((i, j) for i, a, b in L[0] for j, c, d in L[1] if psquare(a * c + b * d, p)),
        None,
    )


def prime(p):
    return p > 1 and all(p % q for q in range(2, isqrt(p) + 1))


def factors(m):
    return [p for p in (5, 7, 17, 19) if m % p == 0]


def part(m):
    P = factors(m)
    for A in product(range(4), repeat=len(P)):
        d = [prod(p for p, r in zip(P, A) if r == i) for i in range(4)]
        for s in product((1, -1), repeat=3):
            yield d[0], 2 * d[1] * s[0], d[2] * s[1], d[3] * s[2]


def vals(C, p):
    sq = [{q * j * j % p for j in range(p)} for q in C]
    L = set()
    for u, v in product(sq[0], sq[1]):
        if (u or v) and (u + v) % p in sq[2] and (u - v) % p in sq[3]:
            L.add(1 if u * v % p == 0 else -1 if (u * u - v * v) % p == 0 else 0)
    return L


def dyad(C):
    a, b, c, d = C
    return any((a + v - c) % 8 == (a - v - d) % 8 == 0 for v in (0, b % 8))


def linear_test(m):
    L = list(part(m))
    assert len(L) == len(set(L)) == 512
    counts = [len(L)]
    for p in (2, 3, *factors(m)):
        L = [C for C in L if (dyad(C) if p == 2 else vals(C, p))]
        counts.append(len(L))
    answer = {(i, j) for C in L for i in vals(C, 3) for j in vals(C, 19)}
    assert answer == {(1, 1), (-1, -1)}
    print("m", m, "counts", counts, "classes", L)

    # Independent finite test of the sign rule using ratios instead of u,v pairs.
    def check(C, p):
        signs = set()
        for u, v in [(1, x) for x in range(p)] + [(0, 1)]:
            V = (u, v, u + v, u - v)
            if any(not (a % p) and b % p for a, b in zip(C, V)):
                continue
            if len({pow(a * b, (p - 1) // 2, p) for a, b in zip(C, V) if b % p}) > 1:
                continue
            signs.add(1 if not u * v % p else -1 if not (u * u - v * v) % p else 0)
        return signs

    for C in part(m):
        for p in (3, *factors(m)):
            assert vals(C, p) == check(C, p)


def instance(B):
    return all(prime(p) and p % 24 == a % 24 for a, p in zip(BASE, B)) and all(
        pow(B[i], (B[j] - 1) // 2, B[j]) == 1
        if pow(BASE[i], (BASE[j] - 1) // 2, BASE[j]) == 1
        else pow(B[i], (B[j] - 1) // 2, B[j]) == B[j] - 1
        for i, j in permutations(range(4), 2)
    )


def new_instance():
    B = []
    for a in BASE:
        p = a + 24 * 14
        while True:
            if (
                prime(p)
                and (a not in (7, 17) or p % 5 == 2)
                and all(psquare(p, b) == psquare(a, c) for b, c in zip(B, BASE))
            ):
                B.append(p)
                break
            p += 24
    assert instance(B)
    return tuple(B)


def check_local():
    # At unramified odd p only the two unit square classes of each k matter.
    # The finite parameter list supplies witnesses, no completeness is assumed.
    count = 0
    for p in range(3, 321, 2):
        if not prime(p):
            continue
        u = next(i for i in range(2, p) if not psquare(i, p))
        for a, b in product([1, u], repeat=2):
            if p == 5 and a != 1:
                continue
            assert local(p, a, b) is not None, (p, a, b)
            count += 1
    print("odd unit tests", count)
    assert count == 258
    for p in range(2, 321):
        if prime(p):
            assert local(p, 119, 1330) is not None
    assert local(2, 119, 1330) == (1, 6)
    print("base local examples at all 66 primes <=320, including bad primes and 2")
    # Explicit rational solutions for each of the three edge problems.
    for k, is_imaginary, u, v, r in [
        (119, False, 5, -1, 238),
        (1330, True, 14, -5, 7980),
        (3230, True, 170, -1, 251940),
    ]:
        A = u**4 - 6 * u * u * v * v + v**4
        B = 4 * u * v * (u * u - v * v)
        x, y = (-k * B, k * A) if is_imaginary else (k * A, k * B)
        assert x == r * r and y and x * x + y * y == k * k * (u * u + v * v) ** 4
        print("rational edge", k, (x, y), "denominator", (u * u + v * v) ** 2)


def rule():
    # The sign lemma uses only 2,3,q, and the index assigned to ell.
    # Here a prime == 7 (mod 24) can also stand for -17 (mod 24).
    for m in (665, 1615):
        h = m // (5 * 19)
        J = "ABCD"
        table = [[0] * 4 for _ in range(4)]
        for V in part(m):
            if not dyad(V) or not vals(V, 5):
                continue
            i, j, k = [
                next(y for y, v in enumerate(V) if v % p == 0) for p in (5, h, 19)
            ]
            assert j == (1 if i < 2 else 0)
            assert vals(V, 3) == ({1} if k < 2 else {-1})
            table[i][k] += 1
        assert table == [[2, 0, 1, 1], [0, 2, 1, 1], [1, 1, 2, 0], [1, 1, 0, 2]]
        print("sign table", m, "row=q, column=ell", J, table)


def extended(base, A, B):
    from math import gcd

    assert instance(base)
    q, r, t, ell = base
    assert len(set(base + A + B)) == 4 + len(A + B)
    assert not (len(A) % 2 or len(B) % 2)
    assert all(prime(p) and p % 24 == 23 and psquare(p, q) for p in A + B)
    n, m = r * t * prod(A), 2 * q * r * ell * prod(B)
    assert n % 8 == 7 and (m // 2) % 8 == 1 and n % 3 == 2
    assert gcd(n, m) == r
    assert q == 5 or psquare(n, 5)
    assert all(psquare(n, p) for p in (q, ell, *B))
    assert all(psquare(m, p) for p in (t, *A))
    assert not psquare(t, r) and not psquare(q, r)
    print("family instance", base, A, B, "K", n, m, n * m // r**2)


def test_triple():
    from math import gcd

    d = 17 * 137
    L = [1, d * 119 // 17**2, d * 1330]

    def K(i, j):
        x = d * L[i] * L[j]
        for p in (2, 5, 7, 17, 19, 137):
            while x % (p * p) == 0:
                x //= p * p
        return x

    assert gcd(17, 137) == 1 and prime(137) and 137 % 24 == 17 and not psquare(137, 5)
    assert (K(1, 0), K(2, 0), K(2, 1)) == (119, 1330, 26030)
    print("triangle with common nonsquare d", d, "k", L, "K", 119, 1330, 26030)


def run():
    assert instance(BASE)
    linear_test(665)
    linear_test(1615)
    check_local()
    rule()
    extended(BASE, (), ())
    extended(new_instance(), (), ())
    extended(BASE, (71, 431), (479, 839))
    test_triple()
    print("FAMILY OK")


if __name__ == "__main__":
    run()
