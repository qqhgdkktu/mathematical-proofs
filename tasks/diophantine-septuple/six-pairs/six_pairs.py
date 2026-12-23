"""Exact controls for the addendum to Proposition 4. Python 3.10+."""

from collections import Counter
import csv
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
from math import isqrt, prod
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def square(x):
    return x >= 0 and isqrt(x.numerator * x.denominator) ** 2 == x.numerator * x.denominator


def root(x):
    assert square(x)
    return Q(isqrt(x.numerator), isqrt(x.denominator))


def neg(p):
    return (p[0], -p[1]) if p else None


def triple(row):
    a, *inside, b = sorted(row)
    c = min(inside, key=abs)
    return (a, b, c), [v for v in inside if v != c]


def test(row, defects=0):
    assert len(row) == len(set(row)) >= 5 and 0 not in row
    (a, b, c), outside = triple(row)
    r = (a*b, a*c, b*c)
    s, t, k = a+b+c, sum(r), a*b*c
    cc = tuple(root(1+w) for w in r)
    boundary = 1 + sum(i*j for i, j in combinations(cc, 2))

    def f(x):
        return prod(x+w for w in r)

    def add(p, q):
        if not p:
            return q
        if not q:
            return p
        x, y = p
        u, v = q
        if u == x and v == -y:
            return None
        if u == x:
            m = (3*x*x+2*t*x+k*s)/(2*y)
        else:
            m = (y-v)/(x-u)
        w = m*m-t-x-u
        z = m*(x-w)-y
        assert z*z == f(w)
        return w, z

    def half(delta):
        # The three equal signs give the greatest of the four abscissae.
        x, y = delta
        assert x > 1 and y
        roots = [root(x+w)*(-1 if y > 0 else 1) for w in r]
        assert prod(roots) == -y
        j = sum(l*h for l, h in combinations(roots, 2))
        point = x+j, -y-sum(roots)*j
        assert point[0] > boundary and point[1]**2 == f(point[0])
        assert add(point, point) == delta
        return point

    P = {}
    for z in outside:
        assert a < z < b and z*(z-c) > 0
        assert all(1+z*u > 0 and square(1+z*u) for u in (a, b, c))
        P[z] = k*z, root(f(k*z))

    count = 0
    N = {}
    for x, y in combinations(outside, 2):
        delta = add(P[x], neg(P[y]))
        d = delta[0]
        u, v = P[x][1]/abs(k), P[y][1]/abs(k)
        gap = ((1+a*b)*(1+x*y)*(2+c*(x+y))
               + (x-a)*(b-x)*(1+c*y) + (y-a)*(b-y)*(1+c*x))
        assert gap > 0 and (d-1)*(x-y)**2 == gap + 2*u*v
        N[x, y] = half(delta)
        M = add(P[x], neg(N[x, y]))
        assert add(M, neg(N[x, y])) == P[y]
        m, n = M[0], N[x, y][0]
        assert m < n and x < m/k < y and f(m) and f(n)
        U = (m-n)**2
        V = 2*(m*n*(m+n+2*t)+k*s*(m+n)+2*k*k)
        W = (m*n-k*s)**2-4*k*k*(m+n+t)
        assert V == k*(x+y)*U and W == k*k*x*y*U
        assert square(k*k*U+W) == square(1+x*y)
        count += not square(1+x*y)
        for h in outside:
            if h != x and h != y:
                assert h*(h-a)*(h-b)*(h-c) < 0
                assert (k+h*n)**2 > 0
                assert k*k*U+k*h*V+h*h*W == k*k*U*(1+h*x)*(1+h*y)
    assert count == defects
    for x, y, z in combinations(outside, 3):
        assert add(N[x, y], N[y, z]) == N[x, z]
        assert min(N[x, y][0], N[y, z][0]) > N[x, z][0]

    gaps = list(zip(outside, outside[1:]))
    best = max(gaps, key=lambda edge: N[edge][0])
    q, point = N[best], None
    for j in range(1, 2*len(gaps)+1):
        next_point = add(point, q)
        assert next_point and next_point[0] > 1
        if point:
            assert point[0] > next_point[0]
        point = next_point
    return best, len(N)


# Rows of the table in kiro_dioph7, rStation 109 v2, and one union.
CASES = (
    ('S1055', '-189/4 -3213/676 -32/9 -5/4 -665/1521 -5/36', 0),
    ('S4133', '-6713/4820 -12404587884/9588301885 -9747036/8089165 283285860/1002165649 3431235/6471332 4820/6713', 0),
    ('S1461+S1462', '-1100/63 -7820/567 -38269/6480 -196/45 -95/112 -243/560 -1147/5040', 1),
)


def controls():
    for label, raw, defects in CASES:
        row = tuple(map(Q, raw.split()))
        best, count = test(row, defects)
        reflected, count2 = test(tuple(-v for v in row), defects)
        assert reflected == (-best[1], -best[0]) and count == count2
        print(label, count, 'pairs, selected gap', *best, 'failed edges', defects)
    almost = list(map(Q, CASES[-1][1].split()))
    try:
        test(almost)
    except AssertionError:
        print('The 20-edge control is rejected as a septuple.')
    else:
        raise AssertionError('The missing edge was overlooked.')


def table(filename):
    path = Path(filename)
    digest = 'd10995b7a9c7158d4530970ab25bce1da10957dc8c75fff2da132891b2ac6496'
    assert sha256(path.read_bytes()).hexdigest() == digest
    seen, subsets = {}, {}
    stats = Counter()
    with path.open(newline='') as fp:
        for record in csv.DictReader(fp):
            row = tuple(sorted(map(Q, record['entries'].split())))
            assert len(row) == 6 and record['id'] not in seen
            seen[record['id']] = row
            for i in range(6):
                key = row[:i] + row[i+1:]
                subsets.setdefault(key, []).append(row[i])
            _, count = test(row)
            stats['rows'] += 1
            stats['pairs'] += count
            stats['zero'] += row[0]*row[-1] == -1
    assert stats == {'rows': 4388, 'pairs': 13164, 'zero': 1}
    for label, raw, _ in CASES:
        assert {z for key in label.split('+') for z in seen[key]} == set(map(Q, raw.split()))
    print('Table checks:', dict(stats))

    # Unions of two actual rows, retaining the table's signs. Check the
    # missing pair against all 21 products before inspecting the gap.
    census = Counter()
    unions = set()
    for common, choices in subsets.items():
        for u, v in combinations(choices, 2):
            if u == v or square(1+u*v):
                continue
            row = tuple(sorted((*common, u, v)))
            _, outside = triple(row)
            if u not in outside or v not in outside:
                continue
            assert row not in unions
            unions.add(row)
            failures = [(x,y) for x,y in combinations(row, 2) if not square(1+x*y)]
            assert failures == [tuple(sorted((u,v)))]
            best, _ = test(row, 1)
            if best == failures[0]:
                census['chosen'] += 1
            elif abs(outside.index(u)-outside.index(v)) == 1:
                census['other adjacent'] += 1
            else:
                census['nonadjacent'] += 1
    assert len(unions) == 14
    assert census == {'chosen': 3, 'other adjacent': 5, 'nonadjacent': 6}
    print('Missing edges in 14 unions:', dict(census))


if __name__ == '__main__':
    controls()
    if len(sys.argv) > 1:
        table(sys.argv[1])
