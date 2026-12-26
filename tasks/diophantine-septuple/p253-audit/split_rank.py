"""Exact local point witnesses and split 2-descent; no imported Selmer or rank data."""

import csv, json, math, sys, os
from fractions import Fraction as F
from itertools import combinations as choose
from collections import Counter
from functools import lru_cache
from math import gcd, isqrt, prod, lcm
from pathlib import Path

small = [p for p in range(2, 2000) if all(p % q for q in range(2, isqrt(p) + 1))]


@lru_cache(None)
def factors(n):
    assert n
    n = abs(n)
    out = {}
    for p in small:
        if p * p > n:
            break
        while n % p == 0:
            n //= p
            out[p] = out.get(p, 0) + 1
    if n > 1:
        assert n < 2000**2
        out[n] = 1
    return out


def model(T):
    shift = T[-1] if len(T) % 2 == 0 else F(0)
    A = [x - shift for x in T if x != shift]
    L = prod(A)
    r = [-L / a for a in A]
    U = -r[0]
    m = lcm(*[(u + U).denominator for u in r])
    R = [int(m * m * (u + U)) for u in r]
    g = prod(p ** (k // 2) for p, k in factors(gcd(*R)).items())
    V = L * F(m, g) ** 2
    return tuple(x // (g * g) for x in R), U * F(m, g) ** 2, V, shift


def sc(x, p):
    if not p:
        return int(x < 0)
    i = 0
    while x % p == 0:
        x //= p
        i ^= 1
    if p == 2:
        return i | ((x - 1) & 6)
    return i + 2 * (pow(x, (p - 1) // 2, p) != 1)


def dim(vs):
    B = {}
    for v in vs:
        while v:
            k = v.bit_length()
            if k not in B:
                B[k] = v
                break
            v ^= B[k]
    return len(B)


def wit(R, p, b):
    g = len(R) // 2
    B = []
    vals = []

    def tryx(x):
        ds = [x - r for r in R]
        if 0 in ds:
            ds[ds.index(0)] = prod(t for t in ds if t)
        c = [sc(t, p) for t in ds]
        if __import__("functools").reduce(int.__xor__, c):
            return False
        v = sum(t << (b * k) for k, t in enumerate(c[:-1]))
        if dim(B + [v]) > len(B):
            B.append(v)
            vals.append(x)
        return len(B) == b * g

    for x in R:
        if tryx(x):
            return vals, B
    if p:
        depth = 4 if p == 2 else 1
        for x, y in choose(R, 2):
            t = abs(x - y)
            e = 0
            while not t % p:
                t //= p
                e += 1
            depth = max(depth, e + (4 if p == 2 else 1))
        for d in range(depth + 1):
            q = p**d
            for u in range(1, 17 if p == 2 else min(p, 40)):
                if u % p:
                    for x in R:
                        if tryx(x + u * q):
                            return vals, B
    return vals, B


def local(R):
    support = sorted({2}.union(*(factors(x - y) for x, y in choose(R, 2))))
    n = len(R) - 1
    rows = []
    globalrows = [0] * (n * (len(support) + 1))
    offset = 0
    proof = {}
    short = []
    for p in [0] + support:
        b = 1 if not p else 3 if p == 2 else 2
        vals, B = wit(R, p, b)
        proof[str(p)] = vals
        if p == 2 and len(B) < b * n // 2:
            from dyadic import image

            for h in range(22):
                if len(B) == b * n // 2:
                    break
                for a in range(8):
                    if len(B) == b * n // 2:
                        break
                    for r in R:
                        z = (r + a * 2**h, 2**h)
                        val = image(R, *z)
                        if not val:
                            continue
                        v = sum(sc(t, p) << (b * i) for i, t in enumerate(val[:-1]))
                        if dim(B + [v]) > len(B):
                            B.append(v)
                            vals.append(z)
                        if len(B) == b * n // 2:
                            break
        if len(B) != b * n // 2:
            short.append((p, b * n // 2 - len(B)))
        rows.extend(v << offset for v in B)
        for j, q in enumerate([-1] + support):
            a = sc(q, p) << offset
            for i in range(n):
                globalrows[n * j + i] |= a << (i * b)
        offset += n * b
    total = len(globalrows)
    assert offset == 2 * total and dim(globalrows) == total
    # Even incomplete sets give a valid upper bound via local self-duality.
    return 2 * total - dim(rows + globalrows) - n, proof, short


def test(sid, T, idx):
    S = tuple(T[j] for j in idx)
    R, U, V, shift = model(S)
    rankbound, cert, missing = local(R)
    return [sid, "".join(str(i + 1) for i in idx), rankbound, missing, cert]


def sample():
    a = json.load(open("rows.json"))
    for r in a:
        yield r["id"], tuple(map(F, r["entries"])), r["ct_status"] == "RANK_ONE"


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    if __debug__:
        for sid, T, old in sample():
            ds = []
            for n in [6] if old else [6, 5, 3, 4]:
                out = []
                for idx in choose(range(6), n):
                    rec = test(sid, T, idx)
                    assert rec[2] >= 0 and not rec[3]
                    out.append(str(rec[2]) + ("?" if rec[3] else ""))
                ds.append("".join(out))
            print(sid, "closed" if old else "open", *ds, flush=True)
