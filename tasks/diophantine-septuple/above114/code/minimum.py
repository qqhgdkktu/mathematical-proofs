"""Minimum among the 30 primes <= 113 for the candidate list in triples.py.

Use python3 minimum.py path/to/sextuples.csv path/to/folder/containing/triples.py
The 43 lower-bound witnesses in lower.csv are checked, not trusted.
"""
import csv
from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
import hashlib
from pathlib import Path
import sys
sys.dont_write_bytecode = True
if not __debug__:
    raise RuntimeError('Run without -O')
if len(sys.argv)>2:
    sys.path.insert(0,sys.argv[2])
from triples import DIGEST, PARTS, PAIRS, TESTS, initial, local_classes, square_class

CHOSEN = (2,3,5,7,11,13,17,19,23,29,31,37,41,43,67,89,97,101,113)


@lru_cache(None)
def minimum(family):
    """Branch on an element of the first set, removing all hit sets."""
    if not family:
        return 0
    return 1 + min(minimum(tuple(m for m in family if not m & bit))
                   for bit in (1 << k for k in range(len(TESTS))) if bit & family[0])


def verify(path):
    assert set(CHOSEN).issubset(TESTS)
    assert hashlib.sha256(path.read_bytes()).hexdigest() == DIGEST
    witnesses = defaultdict(list)
    with Path(__file__).with_name('lower.csv').open(newline='') as f:
        for label, m, x, bits in csv.reader(f):
            witnesses[label].append((int(m), int(x), int(bits)))
    family = []
    counts = [0] * (len(CHOSEN) + 1)
    with path.open(newline='') as f:
        for row in csv.DictReader(f):
            t = tuple(map(Fraction, row['entries'].split()))
            c = [x.numerator for x in t]
            d = [x.denominator for x in t]
            det = {(j,k):c[j]*d[k]-c[k]*d[j] for j,k in PAIRS}
            candidates = initial(c, d, det)
            counts[0] += len(candidates)
            local = {}

            def rejected(m, x, p):
                cls = square_class(x,p)
                if cls == 0:
                    return False
                if p not in local:
                    local[p] = local_classes(c, d, det, p)
                return (m,cls) not in local[p]

            for m, x, bits in witnesses.pop(row['id'], []):
                assert (m,x) in candidates
                actual = sum(1 << k for k,p in enumerate(TESTS) if rejected(m,x,p))
                assert actual == bits and bits
                family.append(bits)
            for k, p in enumerate(CHOSEN, 1):
                candidates = [(m,x) for m,x in candidates if not rejected(m,x,p)]
                counts[k] += len(candidates)
                if not candidates:
                    break
            assert not candidates
    assert not witnesses and len(family) == 43 and counts[0] == 112111
    bound = minimum(tuple(sorted(family,key=int.bit_count)))
    assert bound == len(CHOSEN)
    print('primes tested for optimality',len(TESTS),'largest',max(TESTS))
    print('upper bound',len(CHOSEN),CHOSEN)
    print('initial and survivors',counts)
    print('witnesses',len(family),'minimum for witnesses',bound)
    print('minimum for full list',bound)


if __name__ == '__main__':
    verify(Path(sys.argv[1]))
