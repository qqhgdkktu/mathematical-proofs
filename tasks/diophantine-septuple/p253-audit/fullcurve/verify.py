#!/usr/bin/env python3
"""Verify the complete eight-point conclusion subject only to rank <= 1.

Usage: python3 verify.py [original.json|additional.json]
Only rational entries and the chosen primes are inputs. Python 3.9+.
"""
import json
import sys
from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt, prod
from pathlib import Path

from directions import Model, tangent, times
from pade import norm_direction

if not __debug__:
    raise SystemExit("Enable assertions (no -O).")

HERE = Path(__file__).resolve().parent


def square(z):
    t = z.numerator * z.denominator
    return t >= 0 and isqrt(t) ** 2 == t


def entries(row):
    x = tuple(map(Fraction, row["entries"]))
    assert len(set(x)) == len(x) == 6 and 0 not in x
    assert all(square(1 + a * b) for a, b in combinations(x, 2))
    assert not square(prod(x))
    for a in x:
        assert -1 / a not in x
        assert any(not square(1 - b / a) for b in x if b != a)
    return x


def good(x, p):
    if any(a.denominator % p == 0 for a in x):
        return False
    return len({a.numerator * pow(a.denominator, -1, p) % p for a in x}) == 6


def model(x, p):
    assert p >= 5 and all(p % i for i in range(2, isqrt(p) + 1))
    assert good(x, p)
    f = [1]
    roots = []
    m = p * p
    for a in x[:-1]:
        t = a - x[-1]
        d = t.numerator * pow(t.denominator, -1, m) % m
        roots.append(-pow(d, -1, p) % p)
        f = times(f, [1, d])
    assert len(set(roots)) == 5 and 0 not in roots
    return [z % m for z in f], roots


def points(f, roots, p):
    """Include the single point at infinity. Known points come first."""
    ordinate = {t * t % p: t for t in range(1, p)}
    result = [([1], [0, 0])] + [([p - w, 1], [0, 0]) for w in roots]
    for u in range(p):
        a = sum(c * u**j for j, c in enumerate(f)) % p
        assert (a == 0) == (u in roots)
        if a in ordinate:
            v = ordinate[a]
            result.extend([([(-u) % p, 1], [v, 0]), ([(-u) % p, 1], [p - v, 0])])
    assert len(result) >= 8 and all(P[0] == [0, 1] for P in result[6:8])
    return result


def group_order(roots, p, n1):
    """Count F_(p^2)-points by norms and use the degree-two symmetric power."""
    chi = [-1] * p
    for t in range(1, p):
        chi[t * t % p] = 1
    chi[0] = 0
    non_square = chi.index(-1)
    n2 = 1 + p * p
    for b in range(p // 2 + 1):
        # z=a+b*sqrt(non_square). Character of f(z) equals that of its norm.
        c = non_square * b * b % p
        values = [chi[(i * i - c) % p] for i in range(p)]
        trace = sum(prod(values[a - w] for w in roots) for a in range(p))
        n2 += (2 if b else 1) * trace
    assert (n1**2 + n2) % 2 == 0
    N = (n1**2 + n2) // 2 - p
    assert N > 0 and N % 16 == 0
    return N


def key(P):
    return tuple(P[0]), tuple(P[1])


def cycle(M, N):
    multiples = {}
    Z = ([1], [0, 0])
    while key(Z) not in multiples:
        assert len(multiples) < N
        multiples[key(Z)] = len(multiples)
        Z = M.increment(Z)
    assert Z == ([1], [0, 0]) and N % len(multiples) == 0
    return multiples


def image_sets(M, roots, pts, multiples):
    """Enumerate all points P and test P+T in <D>. Labels start at zero."""
    known, unknown = set(), set()
    for i, P in enumerate(pts):
        singles = [M.branch(P, w) for w in roots]
        double = [M.branch(singles[j], roots[k]) for j, k in combinations(range(5), 2)]
        translates = [P] + singles + double
        assert len({key(Q) for Q in translates}) == 16
        for t, Q in enumerate(translates):
            k = multiples.get(key(Q))
            if k is not None:
                (known if i < 8 else unknown).add((k, t))
    o = len(multiples)
    assert known.isdisjoint(unknown)
    assert len(known) == 8 * gcd(2, o)
    assert {(0, i) for i in range(6)} | {(1, 0), (o - 1, 0)} <= known
    assert unknown == {((-k) % o, t) for k, t in unknown}
    return known, unknown


def prime_factors(n):
    factors = set()
    for i in range(2, isqrt(n) + 1):
        while n % i == 0:
            factors.add(i)
            n //= i
    if n > 1:
        factors.add(n)
    return factors


def saturated(orders):
    """Find a witness r for each prime ell with verified ell-saturation."""
    witness = {}
    for p, (N, o) in sorted(orders.items()):
        assert N % o == 0
        # The maximum possible order in the 2-Sylow subgroup is 2^(v2(N)-3).
        if o % 4 == 0 and (N // o) % 16 == 8:
            witness.setdefault(2, p)
        for ell in sorted(prime_factors(o) - {2}):
            if (N // o) % ell:
                witness.setdefault(ell, p)
    return witness


def verify_row(row):
    x = entries(row)
    qs, aux = row["sieve"], row["aux"]
    assert len(qs) in (1, 2) and len(set(qs + aux)) == len(qs + aux)
    orders, restrictions, details = {}, [], []
    for p in qs + aux:
        f, roots = model(x, p)
        pts = points(f, roots, p)
        N = group_order(roots, p, len(pts))
        M = Model(f, p, p)
        multiples = cycle(M, N)
        o = len(multiples)
        orders[p] = (N, o)
        if p in aux:
            continue
        known, unknown = image_sets(M, roots, pts, multiples)
        dr, start, end = tangent(f, p, o)
        # Second, independent test via a polynomial norm identity.
        assert dr == norm_direction(f, p, o)[0]
        a, b = dr
        assert a and b and all((b - a * w) % p for w in roots)
        restrictions.append(unknown)
        details.append(dict(p=p, C=len(pts), N=N, o=o, direction=dr,
                            start=start, end=end, known=sorted(known), unknown=sorted(unknown)))
    # Rational torsion injects under odd good reduction (also at the residue prime).
    assert gcd(*(N for N, o in orders.values())) == 16
    witness = saturated(orders)
    needed = set().union(*(prime_factors(orders[p][0]) for p in qs))
    assert needed <= witness.keys()
    # With one or two sieve primes the Chinese remainder test reduces to a gcd.
    g = gcd(*(orders[p][1] for p in qs))
    projected = [{(k % g, t) for k, t in R} for R in restrictions]
    assert not set.intersection(*projected)
    used = {ell: witness[ell] for ell in sorted(needed)}
    return dict(id=row["id"], primes=details, orders=orders, witnesses=used,
                common_modulus=g, projected_sizes=list(map(len, projected)), survivors=0)


def main():
    if len(sys.argv) > 2:
        raise SystemExit(__doc__)
    source = Path(sys.argv[1]) if len(sys.argv) == 2 else HERE / "original.json"
    rows = json.loads(source.read_text())
    assert len({r["id"] for r in rows}) == len(rows) > 0
    for row in rows:
        result = verify_row(row)
        print(json.dumps(result, separators=(",", ":")), flush=True)
    print("RANK_AT_MOST_ONE_IMPLIES_EIGHT_POINTS rows=%d one_prime=%d two_primes=%d" %
          (len(rows), sum(len(r["sieve"]) == 1 for r in rows),
           sum(len(r["sieve"]) == 2 for r in rows)))


if __name__ == "__main__":
    main()
