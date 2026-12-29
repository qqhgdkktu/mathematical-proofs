"""Simultaneous descent. A bit represents one pair of global square classes
on a fixed ordered edge. Each local assignment narrows these same bit sets."""

from collections import Counter
from functools import cache, reduce
from itertools import product
from math import gcd, prod
from pathlib import Path
import json
from support import P, PI, mul, edge, xor, pairs, ORIGIN


def small_primes(k):
    primes = tuple(p for p in P if k % p == 0)
    assert k == prod(primes)
    return primes


def gaussian2(s):
    z = (1, 0)
    for p in small_primes(s):
        z = mul(z, (1, 1) if p == 2 else PI[p])
    return z


def sc(a, p):
    """Encode a square class additively. The high bit is valuation parity."""
    assert a
    e = 0
    while a % p == 0:
        a //= p
        e ^= 1
    if p == 2:
        return 4 * e + {1: 0, 3: 1, 5: 2, 7: 3}[a % 8]
    return 2 * e + int(pow(a, (p - 1) // 2, p) != 1)


data = {
    (k, s): (tuple(x), tuple(y))
    for k, s, x, y in json.load(Path(__file__).with_name("tangents.json").open())
}


@cache
def conics(k, s):
    t = xor(k, s)
    g, h = gaussian2(s)
    x, y = data[k, s]
    L = (((1, 1, -s), (g, h, 1)), ((2, -s, -t), x), ((2, -s, t), y))
    for d, r in L:
        assert gcd(*r) == 1 and sum(v * a * a for v, a in zip(d, r)) == 0
    assert x[0] > 0 and y[1] > 0
    return L


@cache
def options(d, r, p):
    """Base tangent or one sign switch. The correction is the Gram determinant identity."""
    out = []
    for j in [-1, 0, 1, 2]:
        if j >= 0 and not r[j]:
            continue
        V = tuple(v * e * (-1 if i == j else 1) for i, (v, e) in enumerate(zip(d, r)))
        out.append((*V, 0 if j == -1 else sc(-prod(d) * d[j], p)))
    return out


def token(T, P, p):
    a, b, c = P
    if p == 2:
        for u, v, w, f in T:
            z = u * a + v * b + w * c
            if z % 8:
                return sc(z, 2) ^ f
        return None
    for u, v, w, f in T:
        z = (u * a + v * b + w * c) % p
        if z:
            return sc(z, p) ^ f
    raise AssertionError((T, P, p))


@cache
def tangent(k, s, p):
    return [options(d, r, p) for d, r in conics(k, s)]


def pair(T, a, b, c, w, p):
    zero = token(T[0], (a, b, c), p)
    A = token(T[1], (a, c, w), p)
    B = token(T[2], (b, c, w), p)
    if None in (zero, A, B):
        return None
    return (zero ^ A) + ((zero ^ B) << (3 if p == 2 else 2))


def dy(s, t):
    m = 32
    R = [[] for i in range(m)]
    for j in range(m):
        R[(2 * j * j) % m].append(j)
    # normalize the first odd coordinate in order c,w. If both are even then a,b are even.
    for c, w in product(range(m), repeat=2):
        if c % 2 and c != 1 or not c % 2 and w % 2 and w != 1:
            continue
        x = s * c * c
        y = t * w * w
        for a in R[(x + y) % m]:
            if not (c % 2 or w % 2):
                continue
            for b in R[(x - y) % m]:
                if (a * a + b * b - x) % m == 0 and (a * a - b * b - y) % m == 0:
                    yield a, b, c, w


# Use immutable tuples in cache.


@cache
def small(s, t):
    return tuple(dy(s, t))


@cache
def roots(p):
    R = [[] for x in range(p)]
    for a in range(p):
        R[a * a % p].append(a)
    return R


def bad(k, s, p):
    t = xor(k, s)
    if p == 2:
        yield from small(s % 32, t % 32)
        return
    R = roots(p)
    assert k % p == 0
    for b in R[1 if t % p == 0 else p - 1]:
        C = range(p) if s % p == 0 else R[2 * pow(s, -1, p) % p]
        W = range(p) if t % p == 0 else R[2 * pow(t, -1, p) % p]
        for c, w in product(C, W):
            yield 1, b, c, w


@cache
def labels(k, s):
    """Intersect the necessary binary affine equations. Normalize a,c>0, so A<0<B."""
    assert (2 * k) % s == 0 and k == prod(small_primes(k))
    P = [2] + [q for q in small_primes(k) if q != 2]
    n = len(P)
    rows = {}
    for p in P:
        T = tangent(k, s, p)
        vals = {pair(T, *v, p) for v in bad(k, s, p)}
        assert None not in vals
        if not vals:
            return ()
        h = 3 if p == 2 else 2
        co = [sc(-1, p)] + [sc(q, p) for q in P] + [sc(q, p) << h for q in P]
        for m in range(1, 1 << (2 * h)):
            par = {(m & v).bit_count() % 2 for v in vals}
            if len(par) > 1:
                continue
            r = par.pop() ^ sum(
                ((m & v).bit_count() % 2) << j for j, v in enumerate(co)
            )
            while r > 1:
                j = r.bit_length() - 1
                if j in rows:
                    r ^= rows[j]
                else:
                    rows[j] = r
                    break
            if r == 1:
                return ()
    L = [1]
    for i in range(1, 2 * n + 1):
        if i in rows:
            L = [v | (((rows[i] & v).bit_count() % 2) << i) for v in L]
        else:
            L += [v | (1 << i) for v in L]

    def val(v):
        return prod(q for j, q in enumerate(P) if v >> j & 1)

    return tuple((-val(v >> 1), val(v >> (n + 1))) for v in L)


@cache
def tagged(k, s, p):
    """Map a rotation in the residue field to a bit mask of possible global lifts."""
    forms = tangent(k, s, p)
    t = xor(k, s)
    assert p % 4 == 3 and s % p
    R = roots(p)
    i = pow(s, -1, p)
    tags = {}
    for j, (A, B) in enumerate(labels(k, s)):
        g = sc(A, p) + 4 * sc(B, p)
        tags[g] = tags.get(g, 0) | (1 << j)
    out = {}
    for a in range(p):
        for b in R[(s - a * a) % p]:
            z = (a * a - b * b) % p
            ws = R[z * pow(t, -1, p) % p] if t % p else (range(p) if z == 0 else ())
            ang = (z * i % p, 2 * a * b * i % p)
            for w in ws:
                mask = tags.get(pair(forms, a, b, 1, w, p), 0)
                if mask:
                    out[ang] = out.get(ang, 0) | mask
    return out


def one(t, p, dom=None, first=False, save=None):
    """Each edge direction is i minus j for i>j. Only merge identical mask vectors."""
    L = (ORIGIN, *t)
    n = len(L)
    F = {(i, j): tagged(*edge(L[i], L[j]), p) for i in range(1, n) for j in range(i)}
    if dom:
        F = {
            e: {a: m & dom[e] for a, m in R.items() if m & dom[e]} for e, R in F.items()
        }
    found = {e: 0 for e in F}
    count = 0
    full = {e: reduce(int.__or__, R.values(), 0) for e, R in F.items()}
    if not all(full.values()):
        return found, 0

    def rec(D, A):
        nonlocal count
        if not D:
            count += 1
            r = {}
            for (i, j), M in F.items():
                c, z = A[i]
                a, b = A[j]
                r[i, j] = M[((a * c + b * z) % p, (a * z - b * c) % p)]
                found[i, j] |= r[i, j]
            if save is not None:
                save.add(tuple(r.values()))
            return first or (save is None and found == full)
        j = min(D, key=lambda x: len(D[x]))
        for c, z in D[j]:
            L2 = {
                i: [
                    (a, b)
                    for a, b in D[i]
                    if (
                        (a * c + b * z) % p,
                        ((b * c - a * z) if i > j else (a * z - b * c)) % p,
                    )
                    in F[max(i, j), min(i, j)]
                ]
                for i in D
                if i != j
            }
            if all(L2.values()) and rec(L2, {**A, j: (c, z)}):
                return True
        return False

    rec({i: list(F[i, 0]) for i in range(1, n)}, {0: (1, 0)})
    return found, count


def stage(t, ps):
    """Keep the entire joint assignment when changing the prime."""

    def cut(dom, i):
        if i == len(ps):
            return True
        p = ps[i]
        G = set()
        if i == len(ps) - 1:
            return one(t, p, dom, first=True)[1] != 0
        d, n = one(t, p, dom, save=G)
        return any(cut(dict(zip(d, row)), i + 1) for row in G)

    return cut(None, 0)


TESTS = (3, 7, 11, 19, 23)


def screen(W):
    E = set().union(*(pairs(t) for t in W))
    assert E == data.keys()
    print(
        "edge types",
        len(E),
        "number of global labels",
        sorted(Counter(len(labels(*e)) for e in E).items()),
        flush=True,
    )
    W = {t for t in W if all(labels(*e) for e in pairs(t))}
    print("compatible with individual descents", len(W), flush=True)
    unlinked = W
    for i, p in enumerate(TESTS, 1):
        unlinked = {t for t in unlinked if stage(t, [p])}
        W = {t for t in W if stage(t, TESTS[:i])}
        assert W <= unlinked
        print("prime", p, "independent", len(unlinked), "linked", len(W), flush=True)
    print("remaining", sorted(W), flush=True)
    return W
