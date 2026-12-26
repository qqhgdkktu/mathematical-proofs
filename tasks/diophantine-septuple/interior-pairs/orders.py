"""Enumerate the order types and check the two positivity identities exactly."""

from collections import Counter
import csv
from io import StringIO
from itertools import combinations
from math import prod
from pathlib import Path
import sys

from six_pairs import CASES, Q, root, square

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def records():
    for zero in range(8):
        entries = set(range(8)) - {zero}
        for triple in combinations(sorted(entries), 3):
            cuts = sorted((*triple, zero))
            outside = entries.difference(triple)
            for x, y in combinations(sorted(outside), 2):
                d, e = sorted(outside - {x, y})
                interior = cuts[0] < x < y < cuts[-1]
                negatives = sum(prod(z-t for t in cuts) < 0 for z in (d, e))
                separated = any(d < t < e for t in cuts)
                yield (zero, *triple, x, y, d, e, int(interior), negatives,
                       int(separated), int(interior and (negatives > 0 or separated)),
                       int(interior and negatives == 2))


def check_counts(write):
    buf = StringIO()
    out = csv.writer(buf, lineterminator='\n')
    out.writerow('zero a b c x y d e interior negative_G separated genus5 nonreal'.split())
    counts = Counter()
    coverage = Counter()
    data = list(records())
    assert len(data) == len(set(data)) == 8*210
    for row in data:
        out.writerow(row)
        z, *_, x, y, d, e, inside, neg, split, g5, nonreal = row
        counts[z, 'total'] += 1
        counts[z, 'inside'] += inside
        counts[z, 'genus5'] += g5
        counts[z, 'nonreal'] += nonreal
        if nonreal:
            coverage[z, x, y] += 1
    ref = [(210,126,105,45), (210,81,68,10), (210,66,53,16), (210,63,56,19)]
    for z in range(8):
        sizes = tuple(counts[z, j] for j in ('total','inside','genus5','nonreal'))
        assert sizes == ref[min(z, 7-z)]
        for x, y in combinations(sorted(set(range(8)) - {z}), 2):
            assert bool(coverage[z, x, y]) == (0 < x < y < 7)
        print('zero', z, *sizes)
    p = Path(__file__).with_name('orders.csv')
    if write:
        p.write_bytes(buf.getvalue().encode())
    assert p.read_bytes() == buf.getvalue().encode()


def controls():
    tested = Counter()
    for name, raw, _ in CASES:
        for sign in (-1, 1):
            row = tuple(sorted(sign*Q(z) for z in raw.split()))
            for triple in combinations(row, 3):
                lo, hi = min(0,*triple), max(0,*triple)
                for x, y in combinations([z for z in row if lo < z < hi and z not in triple], 2):
                    if any(not square(1+z*r) for z in (x,y) for r in triple):
                        continue
                    assert 1+x*y >= 0
                    a, c, b = triple
                    s, t, k = sum(triple), a*b+a*c+b*c, prod(triple)
                    ux, uy = (root(prod(1+z*r for r in triple)) for z in (x,y))
                    L = (ux+uy)**2/(x-y)**2-t-k*(x+y)
                    J = (x-y)**2*(L-1)-2*ux*uy
                    assert L > 1 and J > 0 and ux > 0 and uy > 0
                    if a < x < y < b:
                        R = (1+a*b)*(1+x*y)*(2+c*(x+y))
                        R += (x-a)*(b-x)*(1+c*y)+(y-a)*(b-y)*(1+c*x)
                        assert J == R
                        tested['bracket'] += 1
                    else:
                        if y < 0:
                            a,b,c,x,y = -b,-a,-c,-y,-x
                        assert 0 < x < y < b
                        R = (2+b*(x+y))*((b-x)*(b-y)+x*y*(1+a*b)*(1+b*c))
                        R += (2+a*b+b*c)*(x*(b-y)+y*(b-x)+b*x*y*(2*b-x-y))
                        assert b*b*J == R
                        tested['same_side'] += 1
    assert min(tested['same_side'],tested['bracket']) > 0
    print('Secants in the controls and their reflections:', sorted(tested.items()))


if __name__ == '__main__':
    assert sys.argv[1:] in ([], ['--write'])
    check_counts('--write' in sys.argv)
    controls()
