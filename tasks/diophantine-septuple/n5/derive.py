"""Reproduce the parity certificates by local subdivision and row reduction.

Prime bases are recovered from the differences and constants using lucas.csv.
This search shares the conic parametrization with the short checker cover.py.
It does not read cover.csv.
"""

import collections
from itertools import product
from math import isqrt

from cover import parameters, prime_set
from input_row import Q, choose


def support(R, S, known):
    H = {2}
    for v in [u - v for u, v in choose(R, 2)] + [
        v for c, L in S for v in [c.numerator, c.denominator]
    ]:
        x = abs(v)
        for p in known:
            if x % p == 0:
                H.add(p)
                while x % p == 0:
                    x //= p
            if x == 1:
                break
        assert x == 1
    return sorted(H)


def val(x, p):
    assert x
    e = 0
    while x % p == 0:
        x //= p
        e += 1
    return e


def quad(x, p):
    assert x
    if p == -1:
        return int(x < 0)
    if isinstance(x, Q):
        x = x.numerator * x.denominator
    v = val(x, p)
    x = x // (p**v)
    if p == 2:
        return (v % 2) + 2 * ((x % 8) // 2)
    return (v % 2) + 2 * int(pow(x, (p - 1) // 2, p) != 1)


def local(R, S, p):
    from functools import reduce
    from operator import xor

    test = [(quad(c, p), L) for c, L in S]

    def good(B):
        return all(reduce(xor, (B[i] for i in L), c) == 0 for c, L in test)

    def rec(x, j):
        if p == 2:
            poss = [r for r in R if (x - r) % 2 ** max(0, j - 2) == 0]
            if len(poss) <= 1:
                candidates = [
                    [quad(x - r, p)] if r not in poss else list(range(8)) for r in R
                ]
                yield from product(*candidates)
                return
            yield from rec(x, j + 1)
            yield from rec(x + 2**j, j + 1)
            return
        P = p**j
        groups = collections.defaultdict(list)
        Y = []
        for i, r in enumerate(R):
            if (x - r) % P == 0:
                groups[((r - x) // P) % p].append(i)
                Y.append(None)
            else:
                Y.append(quad(x - r, p))
        if sum(map(len, groups.values())) <= 1:
            yield from product(*[[v] if v is not None else list(range(4)) for v in Y])
            return
        for v in groups:
            yield from rec(x + v * P, j + 1)
        if p < 5000:
            patterns = set()
            for d in range(p):
                if d in groups:
                    continue
                bits = tuple(
                    (j % 2) + 2 * int(pow(d - f, (p - 1) // 2, p) != 1) for f in groups
                )
                patterns.add(bits)
                if len(patterns) == 2 ** len(groups):
                    break
        else:
            patterns = product([j % 2, (j % 2) + 2], repeat=len(groups))
        for pat in patterns:
            Z = Y[:]
            for bits, J in zip(pat, groups.values()):
                for i in J:
                    Z[i] = bits
            yield tuple(Z)

    if p == -1:
        cand = [tuple(int(r > z) for r in R) for z in [min(R) - 1, *R]]
    else:
        cand = list(rec(0, 0)) + [(i,) * 7 for i in range(8 if p == 2 else 4)]
        if p == 2:
            for j in (1, 2):
                for t in (1, 3, 5, 7):
                    cand.append(tuple(quad(Q(t, 2**j) - r, 2) for r in R))
    return {a for a in cand if good(a)}


class Xor:
    def __init__(self):
        self.bb = {}

    def red(self, v):
        while v:
            t = v.bit_length() - 1
            if t in self.bb:
                v ^= self.bb[t]
            else:
                break
        return v

    def add(self, v):
        x = self.red(v)
        if x:
            self.bb[x.bit_length() - 1] = x
        return x


def laws(A, b):
    n = 7 * b
    if not A:
        return [(0, 1)]
    u = next(iter(A))
    eq = Xor()
    for i in range(n):
        eq.add(sum((((w ^ u) >> i) & 1) << (n + j) for j, w in enumerate(A)) ^ (1 << i))
    return [(x, (x & u).bit_count() % 2) for i, x in eq.bb.items() if i < n]


def solve(R, S, H, bound=0):
    U = [-1] + H
    n = len(U)
    G = {}
    for p in U + [
        p
        for p in range(3, bound, 2)
        if p not in H and all(p % q for q in range(2, isqrt(p) + 1))
    ]:
        b = 3 if p == 2 else 1 if p < 0 else 2
        forms = [
            sum((quad(q, p) >> k & 1) << (n * i + j + 1) for j, q in enumerate(U))
            for i in range(7)
            for k in range(b)
        ]
        cand = {sum(v << (i * b) for i, v in enumerate(C)) for C in local(R, S, p)}
        G[p] = [
            (m, c, [f for k, f in enumerate(forms) if m >> k & 1])
            for m, c in laws(cand, b)
        ]
        if not cand:
            return {p: (0, 1)}
    M = {}
    for p, laws_at_p in G.items():
        for m, c, L in laws_at_p:
            f = c
            for g in L:
                f ^= g
            D = {p: (m, c)}
            while f:
                i = f.bit_length() - 1
                if i == 0:
                    return D
                if i not in M:
                    M[i] = (f, D)
                    break
                z, J = M[i]
                f ^= z
                for q, (w, r) in J.items():
                    a, b = D.get(q, (0, 0))
                    if (w, r) == (a, b):
                        del D[q]
                    else:
                        D[q] = (w ^ a, r ^ b)
    return None


if __name__ == "__main__":
    known = sorted(prime_set())
    print("triple,anchor,bad_primes,identities")
    for digits in choose("123456", 3):
        t = "".join(digits)
        for d in "123456":
            if d in t:
                continue
            R, S = parameters(t, d)
            H = support(R, S, known)
            Z = solve(R, S, H, 100)
            if Z:
                row = " ".join(f"{p}={g:x}.{a}" for p, (g, a) in sorted(Z.items()))
                print(t, d, " ".join(map(str, H)), row, sep=",")
