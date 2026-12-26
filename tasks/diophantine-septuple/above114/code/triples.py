"""Rule out unequal square classes in the 3+3 partitions of sextuples.csv.

Usage: python3 triples.py /path/to/sextuples.csv
Python 3.10+ and the adjacent file triple-primes.json suffice.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
from math import gcd, isqrt
from pathlib import Path
import csv
import json
import sys

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
DIGEST = 'd10995b7a9c7158d4530970ab25bce1da10957dc8c75fff2da132891b2ac6496'
PAIRS = tuple(combinations(range(6), 2))
# Encode a partition by its block not containing index zero.
PARTS = tuple(sum(1 << i for i in I) for I in combinations(range(1, 6), 3))


def small_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def checked_primes():
    data = json.loads(Path(__file__).with_name('triple-primes.json').read_text())
    known = set()
    for p in sorted(map(int, data['certificates'])):
        a, factors = data['certificates'][str(p)]
        m = p - 1
        assert p > 100000 and 1 < a < p and pow(a, m, p) == 1
        for r in factors:
            assert r in known or (r <= 100000 and small_prime(r))
            assert (p - 1) % r == 0 and pow(a, (p - 1) // r, p) != 1
            while m % r == 0:
                m //= r
        # The order of a in the unit group mod p is p-1, so p is prime.
        assert m == 1
        known.add(p)
    primes = data['primes']
    assert all(p in known or (p <= 100000 and small_prime(p)) for p in primes)
    return primes


PRIMES = checked_primes()
TESTS = [p for p in range(2, 114) if small_prime(p)]


@lru_cache(None)
def prime_divisors(q):
    factors = []
    for p in PRIMES:
        if q % p == 0:
            factors.append(p)
            while q % p == 0:
                q //= p
            if q == 1:
                return factors
    raise ArithmeticError(f"Incomplete prime list, cofactor {q}")


def valuation(n, q):
    """Exponent of q in n; q may be a coprime basis element."""
    assert n != 0
    e = 0
    while n % q == 0:
        n //= q
        e += 1
    return e


def coprime_basis(values):
    pending = list(set(n for n in values if n > 1))
    basis = []
    while pending:
        n = pending.pop()
        for i, t in enumerate(basis):
            g = gcd(n, t)
            if g > 1:
                basis.pop(i)
                pending.extend({a for a in (g, n // g, t // g) if a > 1})
                break
        else:
            basis.append(n)
    # Check that every input is a product of powers of these coprime elements.
    assert all(gcd(q, t) == 1 for q, t in combinations(basis, 2))
    for n in values:
        assert n > 0
        for q in basis:
            while n % q == 0:
                n //= q
        assert n == 1
    return basis


def distances(c, det, q):
    # r_i = -1/t_i. Off the diagonal this gives v_q(r_i-r_j).
    v = [valuation(a, q) for a in c]
    rows = [dict() for _ in range(6)]
    for (i, j), n in det.items():
        rows[i][j] = rows[j][i] = valuation(n, q) - v[i] - v[j]
    return v, rows


def possible_splits(c, d, det, q):
    # For p|q all valuations are scaled by the same e=v_p(q).
    v, rows = distances(c, det, q)
    vt = [a - valuation(b, q) for a, b in zip(v, d)]
    parts = set()
    for i, row in enumerate(rows):
        # If z is closest to r_i, the distances to the other roots are
        # min(h, e * row[j]) with h = v_p(z-r_i). The indices where
        # this minimum takes the value h change only at the five levels.
        for h in sorted(set(row.values())) + [max(row.values()) + 1]:
            active = {i} | {j for j in row if row[j] >= h}
            # Choose the parities of e and of the unknown distance h
            # independently. This is a safe enlargement of the support.
            for e in (0, 1):
                for parity in (0, 1):
                    mask = 0
                    for j in range(6):
                        dist = parity if j in active else e * row[j]
                        mask |= ((e * vt[j] + dist) % 2) << j
                    if mask.bit_count() == 3:
                        parts.add(mask ^ 63 if mask & 1 else mask)
    return parts


def initial(c, d, det):
    pp = defaultdict(set)
    values = [abs(n) for n in (*c, *d, *det.values())]
    for q in coprime_basis(values):
        for mask in possible_splits(c, d, det, q):
            pp[mask].update(prime_divisors(q))
    # Outside the basis all coefficients are units and the six roots are
    # distinct mod p. Then the odd valuations form 0, 1 or 6 positions.
    candidates = []
    for mask in PARTS:
        # The ordered coefficients give at most one change of sign.
        ds = [1, -1] if mask == 56 else [1]
        for p in sorted(pp[mask]):
            ds.extend([p * x for x in ds])
        candidates.extend((mask, x) for x in ds if x != 1)
    return candidates


def square_class(n, p):
    # Codes multiply by XOR, including the two bits for odd units mod 8.
    e = valuation(n, p)
    u = n // p**e
    if p == 2:
        return 4 * (e % 2) + (u % 8) // 2
    return 2 * (e % 2) + (pow(u, (p - 1) // 2, p) != 1)


def local_classes(c, d, det, p):
    # For each nearest root r_i, sample z=r_i+p^h*u. A unit is needed
    # mod p for odd p and mod 8 for p=2. At distance >= L from every
    # level the parity of h suffices on each interval, L=1 or 3.
    L = 3 if p == 2 else 1
    units = range(1, 8, 2) if p == 2 else range(1, p)
    types = units if p == 2 else [1, next(a for a in units if square_class(a, p))]
    _, rows = distances(c, det, p)
    allowed = set()
    for i, row in enumerate(rows):
        levels = set(row.values())
        for h in {v + k for v in levels for k in range(-L - 1, L + 2)}:
            A, B = p**max(h, 0), p**max(-h, 0)
            for u in units if h in levels else types:
                N, M = A * u * c[i] - B * d[i], B * c[i]
                # 1+t_j*z = g_j/(M*d_j^2), so ratios lose the factor M.
                g = [(N * a + M * b) * b for a, b in zip(c, d)]
                if 0 in g:
                    continue
                classes = [square_class(n, p) for n in g]
                if len(set(classes)) != 2:
                    continue
                mask = sum((x != classes[0]) << j for j, x in enumerate(classes))
                if mask.bit_count() == 3:
                    a, b = set(classes)
                    allowed.add((mask, a ^ b))
    return allowed


def verify(path):
    assert sha256(path.read_bytes()).hexdigest() == DIGEST
    counts = Counter()
    last = []
    with path.open(newline='') as f:
        for i, row in enumerate(csv.DictReader(f)):
            t = tuple(map(Fraction, row['entries'].split()))
            assert row['id'] == f'S{i:04}' and len(t) == len(set(t)) == 6
            assert 0 not in t and list(t) == sorted(t)
            c = [x.numerator for x in t]
            d = [x.denominator for x in t]
            det = {(j, k): c[j]*d[k] - c[k]*d[j] for j, k in PAIRS}
            candidates = initial(c, d, det)
            counts[0] += len(candidates)
            for p in TESTS:
                if not candidates:
                    break
                if p == 113:
                    last.append((row['id'], candidates))
                allowed = local_classes(c, d, det, p)
                candidates = [(m, x) for m, x in candidates
                              if not square_class(x, p) or (m, square_class(x, p)) in allowed]
                counts[p] += len(candidates)
            assert not candidates, (row['id'], candidates)
    assert i == 4387
    print('rows', i+1, 'splits', (i+1)*len(PARTS))
    print('initial', counts[0])
    print('remaining', ' '.join(f'{p}={counts[p]}' for p in TESTS))
    print('before 113', last)
    print('verified: the two classes must be equal')


if __name__ == '__main__':
    verify(Path(sys.argv[1]))
