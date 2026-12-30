"""Exact controls for the product of sixteen signed three by three determinants."""
from csv import DictReader
from fractions import Fraction
from itertools import combinations, product
from lzma import open as xzopen
from math import isqrt, lcm, prod
from pathlib import Path
import sys

signs = list(product([1, -1], repeat=4))

def vandermonde(row):
    x, y, z = row
    return (y-x)*(z-x)*(z-y)

def signed_dets(matrix):
    (a,b,c),(d,e,f),(g,h,i)=matrix
    A, B, C = a*e*i, a*f*h, b*d*i
    D, E, F = b*f*g, c*d*h, c*e*g
    return [A*s*v-B*t*u-C*v+D*t+E*u-F*s for s,t,u,v in signs]

def check(arr):
    den = lcm(*(x.denominator for x in arr))
    values = [int(x*den) for x in arr]
    assert len(set(arr))==len(arr)==6
    roots = [[None]*6 for _ in values]
    for i, j in combinations(range(6), 2):
        n = den*den + values[i]*values[j]
        r = isqrt(n)
        assert r*r == n
        roots[i][j] = roots[j][i] = r
    count = 0
    for A in combinations(range(6), 3):
        if A[0] != 0:
            continue
        B = [i for i in range(6) if i not in A]
        da = vandermonde(values[i] for i in A)
        db = vandermonde(values[j] for j in B)
        ds = signed_dets([[roots[i][j] for j in B] for i in A])
        assert all(ds)
        assert prod(ds) == 256 * den**24 * (da*db)**4
        count += 1
    assert count==10
    return count

def special():
    # A=B=(-1,0,1) includes zero roots. Pair the factors differing in s.
    val = prod(2*(t*u+v)**2-4 for t,u,v in product([1,-1],repeat=3))
    assert val == 256*4**4
    # A=(0,1,3), B=(8,120,777480/8288641) adds the trivial zero vertex to Euler's quintuple.
    print('Euler plus zero', check([Fraction(x) for x in '0 1 3 8 120 777480/8288641'.split()]))
    print('special value', val)

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    special()
    src = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parents[1]/'graph'/'sextuples.csv.xz'
    with xzopen(src,'rt') as f:
        n = sum(check([Fraction(x) for x in row['entries'].split()]) for row in DictReader(f))
    print('input rows', n//10, 'splits', n, 'signed determinants', 16*n)
