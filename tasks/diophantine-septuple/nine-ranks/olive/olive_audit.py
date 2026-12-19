"""Independent finite checks for the regular olive replacement argument."""

from sage.all import QQ, EllipticCurve, prod, pari, prime_range
from itertools import combinations
from collections import Counter
import math
from olive import R, X, f


def sym(xs, t):
    return sum((prod(ci) for ci in combinations(xs, t)), R(0))


def reg(xs):
    a, b, c, d, e = [sym(xs, t) for t in (1, 2, 4, 5, 6)]
    return (a - d) ** 2 - 4 * (1 + e) * (1 + b + c + e)


def odd_lower(h, pull):
    if not h:
        return 0
    z = h.numerator() * h.denominator()
    support = R(1)
    while z.degree() > 0:
        u = z.gcd(z.derivative())
        w = z // u
        support = (support * w) // (w.gcd(support) ** 2)
        z = u
    if pull:
        support = support // support.gcd(f)
    return (1 + pull) * support.degree()


def bound(a, b):
    if not b:
        return odd_lower(a, True)
    h = a * a - f * b * b
    assert h
    if not h.is_square():
        return odd_lower(h, False)
    t = h.sqrt()
    assert a + t and a - t and 4 * (a + t) * (a - t) == 4 * f * b * b
    return odd_lower(2 * (a + t), True)


def pack(a, b):
    d = a.denominator().lcm(b.denominator())
    polys = [R(a * d), R(b * d), d]
    m = math.lcm(*(int(t.denominator()) for p in polys for t in p))
    return tuple(tuple(int(m * t) for t in p) for p in polys)


def branch_checks():
    T = QQ(4) / 3
    bad = {-2, 4, T}
    excluded = Counter()
    stats = Counter()
    failures4 = []
    tests = set()
    for omit in (6, 7):
        kept = [t for t in range(1, 8) if t != omit]
        exc = {
            r
            for t in kept
            for p in (X[t].numerator(), X[t].denominator())
            for r, m in p.roots(QQ)
            if f(r).is_square()
        }
        exc.update(
            r
            for i, j in combinations(kept, 2)
            for r, m in (X[i] - X[j]).numerator().roots(QQ)
            if f(r).is_square()
        )
        assert exc == bad
        for d in range(2, 6):
            for J in combinations(kept, d):
                L = [X[t] for t in J]
                # recover the three coefficients by interpolation
                val0, val1, val2 = [reg(L + [a]) for a in map(QQ, [0, 1, -1])]
                A = (val1 + val2) / 2 - val0
                B = (val1 - val2) / 2
                D = B * B - 4 * A * val0
                assert (
                    A and D == 16 * prod(1 + w * y for w, y in combinations(L, 2)) and D
                )
                for q in (A, D):
                    for z in [q.numerator(), q.denominator()]:
                        assert all(
                            r in bad or not f(r).is_square() for r, m in z.roots(QQ)
                        )
                t = not D.is_square()
                root = (D / (f if t else 1)).sqrt()
                for s in (-1, 1):
                    a = (-B + (0 if t else s * root)) / (2 * A)
                    b = (s * root if t else R(0)) / (2 * A)
                    assert (
                        A * (a * a + f * b * b) + B * a + val0 == 0
                        and b * (2 * A * a + B) == 0
                    )
                    if not b and (not a or a in X.values()):
                        excluded["zero" if not a else "original"] += 1
                        continue
                    assert all(
                        r in bad or not f(r).is_square()
                        for q in [a, b]
                        for r, n in q.denominator().roots(QQ)
                    )
                    candidates = []
                    edges = []
                    for i in kept:
                        u, v = 1 + X[i] * a, X[i] * b
                        r = bound(u, v)
                        edge = pack(u, v)
                        candidates.append((r, i, edge))
                        edges.append(edge)
                    first, second = sorted(candidates, reverse=True)[:2]
                    assert first[0] >= 26 and second[0] >= 16
                    stats[omit, d, bool(t)] += 1
                    failures4.append(edges)
                    tests.update([first[2], second[2]])
    print("Skipped", excluded, "branch counts", sorted(stats.items()), flush=True)
    assert len(tests) == 337 and len(failures4) == 192
    return sorted(tests), failures4


factors = (
    2,
    2,
    3,
    2,
    5,
    3,
    2,
    7,
    11,
    2,
    3,
    13,
    5,
    17,
    19,
    7,
    23,
    2,
    29,
    31,
    3,
    37,
    41,
    43,
    11,
    47,
    13,
)
M = math.prod(factors)
N = M // 2


def reduced(E, n, p):
    z = E.ellmul([-1, 10], n)
    if len(z) < 2:
        return None
    x, y = map(int, z)
    if not (4 * x + 7) % p:
        return None
    t = (2 * x + 46 - 4 * y) * pow(4 * x + 7, -1, p) % p
    w = (t * t - t + 2 - 2 * x) % p
    assert (w * w - (t**4 - 2 * t**3 + 12 * t**2 - 96 * t + 128)) % p == 0
    return t, w


def nonsq(tw, p, edge):
    if tw is None:
        return False
    k, w = tw
    # Evaluate numerator and denominator separately by dot products.
    a, b, c = (sum(z * pow(k, i, p) for i, z in enumerate(poly)) % p for poly in edge)
    if not c:
        return False
    return pow((a + b * w) * pow(c, -1, p) % p, (p - 1) // 2, p) == p - 1


def periods():
    primes = []
    for p0 in prime_range(7, 80000):
        p = int(p0)
        if p == 17:
            continue
        E = pari.ellinit([-23, 78], p)
        if len(E.ellmul([-1, 10], M)) != 1:
            continue
        d = M
        for t in sorted(set(factors)):
            while d % t == 0 and len(E.ellmul([-1, 10], d // t)) == 1:
                d //= t
        primes.append((p, d))
    print("Independent prime count", len(primes), flush=True)
    assert len(primes) == 1477
    return primes


def resieve(tests, edges, primes):
    mask = (1 << len(tests)) - 1
    old = 1
    current = {0: mask}
    for factor in factors:
        new = old * factor
        current = {j + i * old: m for j, m in current.items() for i in range(factor)}
        for p, d in primes:
            if old % d == 0 or new % d:
                continue
            E = pari.ellinit([-23, 78], p)
            # Work with lifted congruence classes and a persistent bit mask.
            parts = {}
            for n, m in current.items():
                t = n % d
                if t not in parts:
                    parts[t] = [0, []]
                parts[t][0] |= m
                parts[t][1].append(n)
            for t, (m, ns) in parts.items():
                tw = reduced(E, t, p)
                rejected = 0
                while m:
                    bit = m & -m
                    m -= bit
                    if nonsq(tw, p, tests[bit.bit_length() - 1]):
                        rejected |= bit
                if rejected:
                    for n in ns:
                        current[n] &= ~rejected
                        if not current[n]:
                            del current[n]
        old = new
        print(
            new, len(current), sum(t.bit_count() for t in current.values()), flush=True
        )
    assert sorted((n, val.bit_count()) for n, val in current.items()) == [
        (0, 337),
        (1, 325),
        (2, 208),
        (3, 264),
        (4, 1),
        (N, 2),
        (N + 1, 131),
        (N + 2, 131),
        (N + 3, 2),
    ]
    checks = [
        (p, reduced(pari.ellinit([-23, 78], p), 4, p)) for p, d in primes if p <= 73
    ]
    hist = Counter(
        sum(any(nonsq(tw, p, edge) for p, tw in checks) for edge in row)
        for row in edges
    )
    assert min(hist) >= 2
    print("Distinct obstruction counts at 4 mod M", hist)


if __name__ == "__main__":
    E = EllipticCurve(QQ, [-23, 78])
    G = E(-1, 10)
    T = E(-6, 0)

    def xmap(P):
        if P in (E(0), 3 * G + T):
            return None
        x, y = P.xy()
        if 4 * x + 7:
            return (2 * x + 46 - 4 * y) / (4 * x + 7)
        return -4 * (x * x - 2 * x - 31) / (2 * x + 46 + 4 * y)

    assert xmap(-3 * G + T) == QQ(23) / 20 == xmap(6 * G)
    assert all(
        xmap(i * G + j * T) == xmap((3 - i) * G + (1 - j) * T)
        for i in range(-18, 20)
        for j in [0, 1]
    )
    tests, edges = branch_checks()
    primes = periods()
    resieve(tests, edges, primes)
