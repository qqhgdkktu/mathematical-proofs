"""Check the six branch values and infinity for every 3+3 split."""
from triples import DIGEST, PARTS
from fractions import Fraction
from hashlib import sha256
from math import isqrt
from pathlib import Path
import csv
import sys

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def square(x):
    n = x.numerator * x.denominator
    return n >= 0 and isqrt(n)**2 == n


def compatible(values):
    ref = next(x for x in values if x)
    return all(square(x * ref) for x in values)


def inspect(path):
    assert sha256(path.read_bytes()).hexdigest() == DIGEST
    count = 0
    with path.open(newline='') as f:
        for i, row in enumerate(csv.DictReader(f)):
            t = [Fraction(x) for x in row['entries'].split()]
            assert row['id'] == f'S{i:04}' and len(t) == len(set(t)) == 6 and 0 not in t
            for j in range(7):
                # For j=6 compare the leading coefficients at infinity.
                F = [1 - x / t[j] for x in t] if j < 6 else t
                for m in PARTS:
                    A = [x for k, x in enumerate(F) if not m >> k & 1]
                    B = [x for k, x in enumerate(F) if m >> k & 1]
                    assert not (compatible(A) and compatible(B)), (row['id'], j, m)
                    count += 1
    assert count == 4388 * 10 * 7
    print('boundary tests', count, 'compatible', 0)


if __name__ == '__main__':
    inspect(Path(sys.argv[1]))
