"""Finite ramification and congruence checks for the Croatian olive.

Run sage -python replacements.py with SageMath 10.10. No input tables.
The original coordinates and their twenty-one products are in olive.py.
"""

from collections import Counter
from itertools import combinations
from math import prod as int_product

from sage.all import QQ, EllipticCurve, lcm, pari, prime_range, prod
from olive import R, X, check, f, failures, roots

FACTORS = (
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
M = int_product(FACTORS)
N = M // 2
assert N == 1329490092321532587045600
BAD = {-2, QQ(4) / 3, 4}


def verify_base():
    E = EllipticCurve(QQ, [-23, 78])
    G, T = E(-1, 10), E(-6, 0)
    assert E.discriminant() == -(2**8) * (5**2) * (17**2)
    gens = E.gens(proof=True, use_database=False)
    assert len(gens) == 1 and gens[0] in (G, -G, G + T, -G + T)
    assert set(E.torsion_points()) == {E(0), T}
    assert (3 * G + T).xy() == (QQ(-7) / 4, QQ(-85) / 8)
    for n, t in enumerate([None, QQ(4) / 3, QQ(4), QQ(-2)]):
        for P in [n * G, (3 - n) * G + T]:
            if t is None:
                assert P in (E(0), 3 * G + T)
            else:
                x, y = P.xy()
                assert (2 * x + 46 - 4 * y) / (4 * x + 7) == t
    print("Saturated generators and exceptional fibres verified.")


def coefficients(values):
    """Coefficients of P_{len(values)+1}(values, y) in descending order."""
    s = [1] + [0] * 5
    for x in values:
        for i in range(5, 0, -1):
            s[i] += x * s[i - 1]
    _, s1, s2, s3, s4, s5 = s
    h, j, ell, m = s1 - s5, 1 - s4, 1 + s2 + s4, s1 + s3 + s5
    return j * j - 4 * s5 * m, 2 * h * j - 4 * (m + s5 * ell), h * h - 4 * ell


def odd_degree(t, pulled_back):
    """Lower bound for the count of odd orders on E over finite k."""
    if not t:
        return 0
    z = t.numerator() * t.denominator()
    odd = prod((q for q, e in z.monic().squarefree_decomposition() if e % 2), R(1))
    if pulled_back:
        return 2 * (odd.degree() - odd.gcd(f).degree())
    return odd.degree()


def ramification(a, b):
    """For T = a + b*w, use its norm or a representative over Q(k)."""
    if b:
        d = a * a - f * b * b
        if not d.is_square():
            return odd_degree(d, False)
        c = d.sqrt()
        assert c * c == d and a + c
        a = 2 * (a + c)
    return odd_degree(a, True)


def encode(a, b):
    """Produce integral A,B,C such that a+b*w = (A+B*w)/C."""
    d = a.denominator().lcm(b.denominator())
    polys = (R(a * d), R(b * d), d)
    scale = lcm([p.denominator() for p in polys])
    rep = tuple(tuple(map(int, (v * scale).list())) for v in polys)
    A, B, C = map(R, rep)
    assert C and A == a * C and B == b * C
    return rep


def branches():
    """Enumerate both signs. The counts here retain the labels and subset."""
    removed = 0
    labels = 0
    for omit in (6, 7):
        base = {i: x for i, x in X.items() if i != omit}
        exceptional = set()
        for x in base.values():
            exceptional |= roots(x.denominator()) | roots(x.numerator())
        for x, z in combinations(base.values(), 2):
            exceptional |= roots((x - z).numerator())
        assert {k for k in exceptional if f(k).is_square()} == BAD
        for size in range(2, 6):
            for subset in combinations(base, size):
                labels += 1
                values = [base[i] for i in subset]
                a, b, c = coefficients(values)
                d = b * b - 4 * a * c
                assert d == 16 * prod(1 + y * z for y, z in combinations(values, 2))
                for t in (a, d):
                    assert t and all(
                        k in BAD or not f(k).is_square() for k in roots(t.numerator())
                    )
                split = d.is_square()
                r = (d if split else d / f).sqrt()
                assert r * r * (1 if split else f) == d
                for sign in (-1, 1):
                    u = (-b + sign * r) / (2 * a) if split else -b / (2 * a)
                    v = 0 * u if split else sign * r / (2 * a)
                    assert (
                        a * (u * u + f * v * v) + b * u + c == 0
                        and (2 * a * u + b) * v == 0
                    )
                    if not v and (not u or u in X.values()):
                        removed += 1
                        continue
                    yield omit, subset, u, v, base
    assert (labels, removed) == (112, 32)


def prepare():
    """Build two necessary alternative tests per branch and all six at 4G."""
    t = QQ(-4) / 3
    x4, y4 = (4 * EllipticCurve(QQ, [-23, 78])(-1, 10)).xy()
    assert t == (2 * x4 + 46 - 4 * y4) / (4 * x4 + 7)
    w = t * t - t + 2 - 2 * x4
    assert w * w == f(t)
    old = {i: x(t) for i, x in X.items()}
    tab, scores = {}, Counter()
    tests, all_edges = set(), []
    for omit, subset, u, v, base in branches():
        edges = {i: (1 + x * u, x * v) for i, x in base.items()}
        top = sorted(
            ((ramification(a, b), i) for i, (a, b) in edges.items()), reverse=True
        )[:2]
        tab.setdefault((omit, len(subset), bool(v)), []).append(
            tuple(r for r, _ in top)
        )
        assert top[0][0] >= 26 and top[1][0] >= 16
        coded = {i: encode(a, b) for i, (a, b) in edges.items()}
        tests.update(coded[i] for _, i in top)
        all_edges.append(tuple(coded.values()))
        y = u(t) + v(t) * w
        assert y and y not in old.values()
        a, b, c = coefficients([old[i] for i in subset])
        assert a * y * y + b * y + c == 0
        scores[21 - len(failures({**old, omit: y}))] += 1
    assert len(all_edges) == 192 and len(tests) == 337
    assert sum(len(v) for key, v in tab.items() if key[2]) == 62
    print("omitted, subset size, w-dependent, marked count, two lower bounds")
    for key in sorted(tab):
        pairs = tab[key]
        print(*key, len(pairs), min(p[0] for p in pairs), min(p[1] for p in pairs))
    assert scores == {15: 16, 17: 58, 18: 67, 19: 51}
    print("Exact scores at 4G", sorted(scores.items()))
    return sorted(tests), all_edges


def add(p, U, V):
    """Affine chord law over the prime field. None is the origin."""
    if U is None:
        return V
    if V is None:
        return U
    x, y = U
    u, v = V
    if x == u:
        if (y + v) % p == 0:
            return None
        m = (3 * x * x - 23) * pow(2 * y, -1, p) % p
    else:
        m = (v - y) * pow(u - x, -1, p) % p
    a = (m * m - x - u) % p
    return a, (m * (x - a) - y) % p


def multiple(p, n):
    V, U = (p - 1, 10 % p), None
    while n:
        if n & 1:
            U = add(p, U, V)
        n >>= 1
        V = add(p, V, V)
    return U


def periods():
    for prime in prime_range(7, 80000):
        if prime == 17:
            continue
        p = int(prime)
        d = int(pari.ellinit([-23, 78], p).ellorder([-1, 10]))
        if M % d == 0:
            assert d > 1 and multiple(p, d) is None
            yield p, d


def parameter(p, n):
    U = multiple(p, n)
    if U is None:
        return None
    x, y = U
    d = (4 * x + 7) % p
    if not d:
        return None
    k = (2 * x + 46 - 4 * y) * pow(d, -1, p) % p
    return k, (k * k - k + 2 - 2 * x) % p


def nonsquare(p, tw, test):
    if tw is None:
        return False
    k, w = tw

    def ev(poly):
        z = 0
        for a in reversed(poly):
            z = (z * k + a) % p
        return z

    A, B, C = test
    z = (ev(A) + ev(B) * w) * ev(C) % p
    return pow(z, (p - 1) // 2, p) == p - 1


def filter_prime(p, d, current, tests):
    params, passed, out = {}, {}, {}
    for n, indexes in current.items():
        m = n % d
        if m not in params:
            params[m] = parameter(p, m)
        kept = []
        for i in indexes:
            key = m, i
            if key not in passed:
                passed[key] = not nonsquare(p, params[m], tests[i])
            if passed[key]:
                kept.append(i)
        if kept:
            out[n] = kept
    return out


def sieve(tests, primes):
    current = {0: list(range(len(tests)))}
    old, active = 1, 0
    for factor in FACTORS:
        new = old * factor
        current = {
            n + j * old: inds for n, inds in current.items() for j in range(factor)
        }
        for p, d in primes:
            if new % d == 0 and old % d:
                before = sum(map(len, current.values()))
                current = filter_prime(p, d, current, tests)
                active += sum(map(len, current.values())) < before
        old = new
        print("sieve", new, len(current), sum(map(len, current.values())), active)
    assert old == M and active == 344
    assert set(current) == {0, 1, 2, 3, 4, N, N + 1, N + 2, N + 3}
    print("First pass", sorted((n, len(ids)) for n, ids in current.items()))


def remove_four(primes, all_edges):
    """For each marked branch find two different failing edges on 4 mod M."""
    blocked = [set() for _ in all_edges]
    for p, d in primes:
        tw = parameter(p, 4)
        for j, edges in enumerate(all_edges):
            if len(blocked[j]) < 2:
                blocked[j].update(
                    i for i, row in enumerate(edges) if nonsquare(p, tw, row)
                )
        if all(len(row) >= 2 for row in blocked):
            print("4 mod M excluded with periods dividing M and primes through", p)
            return
    raise AssertionError("insufficient witnesses at 4 mod M")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so that the mathematical checks are enabled")
    check()
    verify_base()
    tests, rows = prepare()
    primes = list(periods())
    assert len(primes) == 1477
    sieve(tests, primes)
    remove_four(primes, rows)
    print("Necessary n mod", N, "in {0,1,2,3} on both torsion translates.")
    print("For an ordinary parameter this forces |n| >=", N - 3)
