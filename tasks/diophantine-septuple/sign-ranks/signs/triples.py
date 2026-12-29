"""Conic signs and two incompatible triples. Standard Python 3.10+."""
from itertools import product, combinations
from math import gcd, isqrt

if not __debug__:
    raise RuntimeError("Run without -O")


def mul(x, y):
    a, b = x[:2]
    c, d = y[:2]
    return a*c-b*d, a*d+b*c


def bar(x):
    return x[0], -x[1]


def dot(x, y):
    return x[0]*y[0]+x[1]*y[1]


def times(x, v):
    return tuple(t*v for t in x)


def norm(x):
    return dot(x, x)


def red(x, p=7):
    return tuple(t % p for t in x)


def chi(n, p=7):
    v = pow(n % p, (p-1)//2, p)
    return -1 if v == p-1 else v


def prime(n):
    return n >= 2 and all(n % t for t in range(2, isqrt(n)+1))


def square_root(n):
    r = isqrt(n)
    assert r*r == n
    return r


# Basis of the unit circle at 7 and all projective lifts (u,v).
G = [(1, 0)]
for j in range(7):
    G.append(red(mul(G[-1], (2, 2))))
assert len(set(G)) == 8 and G[4] == (-1 % 7, 0)
DIRECTIONS = {}
for u, v in [(1, j) for j in range(7)]+[(0, 1)]:
    cs = (u*u-v*v, 2*u*v)
    exponent = G.index(red(times(cs, pow(u*u+v*v, -1, 7))))
    DIRECTIONS[exponent] = cs
assert len(DIRECTIONS) == 8


def bilinear(h, t, x):
    return mul(h, mul(t, x))[0] - t[2]*x[2]


def sign_at(h, t, k):
    cs = DIRECTIONS[k]
    signs = set()
    for w in range(7):
        x = (*cs, w)
        if bilinear(h, x, x) % 7:
            continue
        j = bilinear(h, t, x)
        if j % 7:
            signs.add(chi(j))
        else:
            scales = [a for a in range(1, 7) if red(times(t, a)) == red(x)]
            assert len(scales) == 1
            signs.add(chi(scales[0]))
    assert len(signs) <= 1
    return next(iter(signs), 0)


def row(h, t):
    assert red(t) != (0, 0, 0) and bilinear(h, t, t) % 7 == 0
    z = [sign_at(h, t, k) for k in range(8)]
    assert z[4:] == [-s for s in z[:4]]
    return frozenset(i for i, s in enumerate(z) if s == 1)


def shift(v, s):
    return frozenset((i+s) % 8 for i in v)


BASE = {0: frozenset([0, 3, 5]), 1: frozenset([0, 7]), -1: frozenset([0, 1])}


def check_table():
    assert len({red(times(g, s)) for g in G for s in [1, 2, 4]}) == 24
    count = 0
    for k, g in enumerate(G):
        for s in [1, 2, 4]:
            h = times(g, s)
            table = {}
            for t in product(range(7), repeat=3):
                if t == (0, 0, 0) or bilinear(h, t, t) % 7:
                    continue
                a = row(h, t)
                table[a] = table.get(a, 0)+1
                count += 1
            b = shift(BASE[k % 2], -(k//2))
            assert table == {b: 24, shift(b, 4): 24}
            if s == 1:
                print("index", k, "positive directions", sorted(b), sorted(shift(b, 4)))
    assert count == 1152
    print("checked conic vectors", count)


def predicted(e, bits):
    # Balance signs on each of the two complete subgraphs.
    sub = [[i for i in range(len(e)) if e[i] == c] for c in (0, 1)]
    def val(i, j):
        if i == j:
            return 0
        return bits[tuple(sorted([i, j]))]
    a = {i: val(i, g[0]) for g in sub for i in g}
    def bit(i, j):
        return val(i, j) ^ a[i] ^ a[j]
    if any(bit(i, j) for g in sub for i, j in combinations(g, 2)):
        return False
    return any(all(len({bit(i, j) for j in h}) <= 1 for i in g)
               for g, h in [sub, sub[::-1]])


def actual(e):
    allowed = set()
    for x in product(range(8), repeat=len(e)-1):
        a = (0, *x)
        bits = []
        for i, j in combinations(range(len(e)), 2):
            b = BASE[e[i]-e[j]]
            d = (a[i]-a[j]) % 8
            if d in b:
                bits.append(0)
            elif (d+4) % 8 in b:
                bits.append(1)
            else:
                break
        else:
            allowed.add(tuple(bits))
    return allowed


def check_graph():
    # Up to permutations, sorted group membership covers every case.
    count = 0
    for n in range(1, 6):
        edges = list(combinations(range(n), 2))
        for m in range(n+1):
            e = [0]*m+[1]*(n-m)
            brute = actual(e)
            for s in product((0, 1), repeat=len(edges)):
                assert predicted(e, dict(zip(edges, s))) == (s in brute)
                count += 1
    print("checked signed complete graphs up to five vertices", count)


def f(h, t):
    u = (1-t*t, 2*t)
    return mul(h, mul(u, u))


def tests(H, t):
    x = f(H[1], t)
    return [dot(x, h) for h in (H[0], H[2], H[3])]


def local(H, bad, which):
    o, x, y, z = H
    d = abs(2*norm(x)*norm(y)*norm(z)*y[1]*z[1]*mul(y, bar(z))[1])
    for p in bad:
        assert prime(p) and d % p == 0
        while d % p == 0:
            d //= p
    assert d == 1
    j, k = dot(x, z), dot((1, -239), y)
    assert k % 8 == 1
    counts = dict(frames=0, varying_x=0, special=0)
    for p in sorted(set(bad) | {a for a in range(3, 2000) if prime(a)}):
        if p == 2:
            continue
        if chi(j, p) == 1 or chi(k, p) == 1:
            counts["frames"] += 1
            continue
        if which == "A" and p in (7, 53):
            t, i = (0, 2) if p == 7 else (2, 1)
            a, b = tests(H, t), tests(H, t+p)
            assert (1+t*t) % p and a[i] % p == 0
            assert ((b[i]-a[i])//p) % p == (3 if p == 7 else 21)
            assert all(chi(a[l], p) == 1 for l in range(3) if l != i)
            counts["special"] += 1
            continue
        if which == "B" and p == 29:
            pivots = (0, 5, 5, 3)
            assert all((1+t*t) % p for t in pivots)
            V = [f(h, t) for h, t in zip(H, pivots)]
            values = [dot(a, b) % p for a, b in combinations(V, 2)]
            assert values == [28, 24, 5, 16, 7, 5] and all(chi(u, p) == 1 for u in values)
            counts["special"] += 1
            continue
        assert any((1+t*t) % p and all(chi(a, p) == 1 for a in tests(H, t))
                   for t in range(min(p, 1000))), p
        counts["varying_x"] += 1
    # Lower endpoint of the character-sum bound.
    assert 2000-8*14 > 0 and (2000-8*14)**2 > 41**2*2000
    print("local finite checks at odd primes", counts)


def label(h, unit, conjugate):
    a = bar(h) if conjugate else h
    return mul(a, (0, 1)) if unit else a


def orientations(H):
    o, x, y, z = H
    p, q = norm(y), norm(z)//2
    assert norm(z) == 2*q
    assert all(prime(r) and chi(r) == 1 for r in (2, p, q))
    survivors = []
    for a, b, c, d in product((0, 1), repeat=4):
        T = [o, x, label(y, a, b), label(z, c, d)]
        # Weaken the condition by allowing both signs independently at every edge.
        if all(dot(u, v) % 8 in {0, 1, 4, 7} for u, v in combinations(T, 2)):
            survivors.append((a, b, c, d))
    assert survivors == [(0, 0, 0, 0), (0, 1, 0, 0)]
    assert chi(dot(y, z), p) == 1 and chi(mul(y, z)[0], p) == -1
    print("norms", [norm(h) for h in H], "dyadic cases", survivors, "excluded by", p)


def verify(which, y, z, bad, expected):
    H = ((1, 0), (1, 1), y, z)
    assert mul(H[1], mul((5, -12), (5, -12))) == (1, -239)
    assert norm((5, -12)) == 13**2
    assert all(dot(a, b) != 0 for a, b in combinations(H, 2))
    print("example", which)
    orientations(H)
    edges = [(1, 0), (2, 0), (3, 0), (1, 2), (1, 3), (2, 3)]
    rows = []
    for i, j in edges:
        h = mul(H[i], bar(H[j]))
        v = (5, -12) if (i, j) == (1, 3) else (1, 0)
        c = square_root(mul(h, mul(v, v))[0])
        assert c
        t = (*v, -c)
        assert gcd(*t) == 1 and bilinear(h, t, t) == 0
        a = row(h, red(t))
        rows.append(a)
        print("edge", i, j, "h", h, "T", t, "directions", sorted(a))
    assert rows == list(map(frozenset, expected))
    for omit in (None, 0, 1, 2, 3):
        ids = [i for i in range(4) if i != omit]
        good = []
        for v in product(range(8), repeat=len(ids)-1):
            t = dict(zip(ids, (0, *v)))
            if all((t[i]-t[j]) % 8 in row for (i, j), row in zip(edges, rows)
                   if omit not in (i, j)):
                good.append(t)
        if omit is None or (omit == 0 and which == "A"):
            assert not good
        else:
            assert len(good) == 2
        print("omit", omit, "solutions up to common translation", len(good))
    local(H, bad, which)


if __name__ == "__main__":
    check_table()
    check_graph()
    verify("A", (225, -104), (81, -221),
           (2, 3, 13, 17, 353, 27701, 61441),
           ([0, 7], [0, 7], [0, 1], [0, 3, 5], [2, 4, 7], [0, 3, 6]))
    verify("B", (1849, -624), (5929, -85),
           (2, 3, 5, 13, 17, 19, 47, 3967, 3808177, 17580133),
           ([0, 7], [0, 1], [0, 2, 5], [0, 3, 6], [6, 7], [0, 7]))
    print("Finite checks passed. Unbounded proofs and assumptions are in sign-ranks.pdf.")
