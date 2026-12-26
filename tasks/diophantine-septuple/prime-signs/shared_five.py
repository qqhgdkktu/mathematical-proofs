"""Find all common five-element subsets in the sextuple table, up to global sign.

For each, run the repeated-product test for a single additional rational.
The table is written only if both known candidates pass the sign test and
are the entire output among extensions distinct from the five anchors.
"""
from collections import Counter, defaultdict
import csv
from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt, lcm
from pathlib import Path
import sys

import census as c
from deletion import count

HERE = Path(__file__).resolve().parent


def overlaps():
    rows = defaultdict(list)
    catalogue = set()
    with (HERE / 'data/sextuples.csv').open() as source:
        for record in csv.DictReader(source):
            entries = tuple(map(Fraction, record['entries'].split()))
            c.normalize(entries)  # all fifteen pair conditions
            for sign in (1, -1):
                signed = tuple(sorted(sign * a for a in entries))
                assert signed not in catalogue
                catalogue.add(signed)
                for i, x in enumerate(signed):
                    rows[signed[:i] + signed[i + 1:]].append((record['id'], sign, x))
    assert len(catalogue) == 8776
    assert Counter(map(len, rows.values())) == {1: 52480, 2: 88}
    result = []
    for anchors, values in rows.items():
        if len(values) != 2 or values[0][1] == -1:
            continue
        opposite = tuple(-x for x in reversed(anchors))
        assert rows[opposite] == [(i, -s, -x) for i, s, x in values]
        result.append((anchors, values))
    assert len(result) == 44
    return result


def normalized(anchors):
    q = lcm(*(x.denominator for x in anchors))
    numerators = tuple(int(q*x) for x in anchors)
    g = gcd(*numerators)
    b = tuple(x//g for x in numerators)
    assert g in (1, 2)
    return q, g, b


def check_factors(d):
    # Certify that the shorter sieve is complete for this particular input.
    n, size = d, 1
    for p in c.PRIMES:
        if n == 1:
            break
        power = 0
        while n % p == 0:
            power += 1
            n //= p
        size *= power + 1
    assert n == 1
    actual = set(c.divisors(d))
    assert len(actual) == size and all(v > 0 and d % v == 0 for v in actual)


def square(n):
    return n >= 0 and isqrt(n)**2 == n


def run():
    data = [(t, values, *normalized(t)) for t, values in overlaps()]
    c.LIMIT = 1 + isqrt(max(max(0, *b)-min(0, *b) for *_, b in data))
    c.PRIMES = c.sieve(10_000)
    out = csv.writer(sys.stdout, lineterminator='\n')
    out.writerow(['first', 'second', 'second_sign', 'anchors', 'q', 'g', 'x', 'y',
                  'x_classes', 'y_classes', '1+xy', 'failure', 'comparisons', 'survivors'])
    reasons = Counter()
    total = retained = 0
    for t, ((first, sign, x), (second, other, y)), q, g, b in data:
        assert sign == 1 and x != y and len({*t, x, y}) == 7
        # The two extra fibres each contain two points, distinct from branch points.
        assert all(1 + a*z > 0 for a in t for z in (x, y))
        for a, d in combinations((0,) + b, 2):
            check_factors(abs(a-d))
        work, survivors, hits = c.solve(b)
        assert {z*q/g for z in hits}.difference(t) == {x, y}
        classes = [count(b, a*g/q) for a in (x, y)]
        assert all(m < 15 for m in classes)
        r = 1 + x*y
        if r < 0:
            reason = 'negative'
        elif not square(r.denominator):
            reason = 'denominator'
        else:
            assert not square(r.numerator)
            reason = 'numerator'
        reasons[reason] += 1
        total += work
        retained += survivors
        out.writerow([first, second, other, ' '.join(map(str, t)), q, g, x, y,
                      *classes, r, reason, work, survivors])
    assert reasons == {'numerator': 37, 'denominator': 4, 'negative': 3}
    assert (total, retained) == (2040870432, 4113472)


if __name__ == '__main__':
    run()
