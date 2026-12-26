"""Rational square-class descent for a quartet and a pair.
Run python3 -B quartets.py sextuples.csv > quartets.txt in this directory.
Use a Python interpreter with cypari2 for the deterministic primality test.
"""

import csv
import hashlib
import json
import sys
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
from math import gcd, lcm, prod
from pathlib import Path

from cypari2 import Pari

import triples as t


def rows():
    path = Path(sys.argv[1])
    assert hashlib.sha256(path.read_bytes()).hexdigest() == t.DIGEST
    for i, r in enumerate(csv.DictReader(path.open())):
        B = tuple(map(Fraction, r["entries"].split()))
        assert r["id"] == f"S{i:04}" and len(set(B)) == 6 and B == tuple(sorted(B))
        yield r["id"], B


def coeff(B):
    c = tuple(x.numerator for x in B)
    d = tuple(x.denominator for x in B)
    det = {(i, j): c[i] * d[j] - c[j] * d[i] for i, j in t.PAIRS}
    return c, d, det


def masks(c, d, det):
    pp = defaultdict(set)
    values = [abs(n) for n in (*c, *d, *det.values())]
    for q in t.coprime_basis(values):
        v, rows = t.distances(c, det, q)
        tv = sum(
            ((a - t.valuation(b, q)) % 2) << i for i, (a, b) in enumerate(zip(v, d))
        )
        for i, row in enumerate(rows):
            for h in sorted(set(row.values())) + [max(row.values()) + 1]:
                active = (1 << i) | sum(1 << j for j in row if row[j] >= h)
                fixed = tv ^ sum((row[j] % 2) << j for j in row if row[j] < h)
                for m in (fixed, active, active ^ fixed):
                    if m.bit_count() in (2, 4):
                        pp[m if m.bit_count() == 2 else m ^ 63].add(q)
    return pp


MASKS = tuple((1 << i) | (1 << j) for i, j in t.PAIRS)


def configs(c, d, det, p):
    L = 3
    units = range(1, 8, 2)
    _, rows = t.distances(c, det, 2)
    for i, row in enumerate(rows):
        levels = set(row.values())
        for h in {v + k for v in levels for k in range(-L - 1, L + 2)}:
            A, B = 2 ** max(h, 0), 2 ** max(-h, 0)
            for u in units:
                N, M = A * u * c[i] - B * d[i], B * c[i]
                g = [(N * a + M * b) * b for a, b in zip(c, d)]
                if 0 not in g:
                    yield tuple(t.square_class(x, 2) for x in g)


def roots(c, d):
    L = lcm(*c)
    R = [-b * (L // a) for a, b in zip(c, d)]
    g = gcd(*(r - R[0] for r in R))
    return [(r - R[0]) // g for r in R]


@lru_cache(None)
def chars(p):
    return [int(pow(i, (p - 1) // 2, p) != 1) for i in range(p)]


def odd(c, d, R, p):
    # x is an affine transform of z and F_i/F_j=(t_i/t_j)*(x-R_i)/(x-R_j).
    chi = chars(p)
    coeff = [t.square_class(a * b, p) for a, b in zip(c, d)]
    yield coeff  # x not integral
    vector = [0] * 6

    def walk(branch, depth):
        if len(branch) == 1:
            i = next(iter(branch))
            for val in range(4):
                vector[i] = val
                yield vector
            return
        partition = {}
        for i, r in branch.items():
            a, b = divmod(r, p)
            partition.setdefault(b, {})[i] = a
        for u in range(p):
            for r, group in partition.items():
                if r == u:
                    continue
                k = (2 * (depth % 2)) ^ chi[u - r]
                for i in group:
                    vector[i] = coeff[i] ^ k
            if u not in partition:
                yield vector
            else:
                yield from walk(partition[u], depth + 1)

    yield from walk(dict(enumerate(R)), 0)


def allowed_classes(c, d, det, R, p):
    classes = configs(c, d, det, p) if p == 2 else odd(c, d, R, p)
    ans = defaultdict(int)
    for vs in classes:
        if len(set(vs)) != 2:
            continue
        m = sum((x != vs[0]) << i for i, x in enumerate(vs))
        if m.bit_count() not in (2, 4):
            continue
        a, b = set(vs)
        ans[m if m.bit_count() == 2 else m ^ 63] |= 1 << (a ^ b)
    return ans


def filter_unique(m, c, d, det, p):
    # At a unique collision with unit coefficients, an odd class ratio
    # forces the other four values there to have one quadratic character.
    if any(x % p == 0 for x in (*c, *d)):
        return True
    pairs = [(i, j) for (i, j), v in det.items() if not v % p]
    if len(pairs) != 1:
        return True
    i, j = pairs[0]
    if m != (1 << i) | (1 << j):
        return False
    return (
        len(
            {
                pow((c[i] * d[k] - d[i] * c[k]) * d[k], (p - 1) // 2, p)
                for k in range(6)
                if k != i and k != j
            }
        )
        == 1
    )


def split(mask, items):
    while mask:
        bit = mask & -mask
        yield items[bit.bit_length() - 1]
        mask ^= bit


def translate(mask, images):
    value = 0
    for v in split(mask, images):
        value ^= v
    return value


def cut(state, accepted, p):
    pp, base, reps = state
    images = [t.square_class(x, p) for x in pp]
    # Lift each element in the image of the subspace once, obtain a kernel basis.
    lifts = {0: 0}
    kernel = []
    for b in base:
        v = translate(b, images)
        if v in lifts:
            kernel.append(b ^ lifts[v])
        else:
            lifts.update({i ^ v: m ^ b for i, m in lifts.items()})
    if all(accepted & (1 << (translate(r, images) ^ i)) for r in reps for i in lifts):
        return state
    new = []
    for r in reps:
        h = translate(r, images)
        new.extend(r ^ m for i, m in lifts.items() if accepted & (1 << (h ^ i)))
    assert new[0] == 0
    return pp, kernel, new


def inspect(B, qfac, scope=MASKS):
    c, d, det = coeff(B)
    R = roots(c, d)
    mm = masks(c, d, det)
    status = {}
    targets = {}
    for m in scope:
        if any(q not in qfac for q in mm[m]):
            status[m] = "U"
            continue
        pp = {p for q in mm[m] for p in qfac[q]}
        primes = [p for p in sorted(pp) if p <= 113 or filter_unique(m, c, d, det, p)]
        if m in (3, 48):
            primes.append(-1)
        targets[m] = (primes, [1 << j for j in range(len(primes))], [0])
    for p in SMALL:
        if not targets:
            break
        allowed = allowed_classes(c, d, det, R, p)
        for m in list(targets):
            targets[m] = cut(targets[m], allowed[m] | 1, p)
            _, basis, reps = targets[m]
            if not basis and len(reps) == 1:
                status[m] = str(p)
                del targets[m]
    for m, (pp, base, reps) in targets.items():
        vs = reps[:]
        for b in base:
            vs.extend([b ^ r for r in vs])
        status[m] = "D" + ",".join(str(prod(split(r, pp))) for r in vs if r)
    return status


SMALL = [p for p in range(2, 504) if t.small_prime(p)]


def proven():
    pari = Pari()
    known = set()
    lookup = json.loads(Path(__file__).with_name("factors.json").read_text())
    for q, ps in lookup.items():
        n = int(q)
        assert n > 1 and ps == sorted(set(ps))
        for p in ps:
            assert p >= 2 and n % p == 0
            while n % p == 0:
                n //= p
            known.add(p)
        assert n == 1
    assert all(pari(p).isprime() for p in sorted(known))
    return {int(q): pp for q, pp in lookup.items()}


if __name__ == "__main__":
    Qfac = proven()
    for label, B in rows():
        status = inspect(B, Qfac)
        print(label, *(status[m] for m in MASKS), flush=True)
