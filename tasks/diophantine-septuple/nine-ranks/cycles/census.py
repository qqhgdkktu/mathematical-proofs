"""Count cycle classes that match the zero mark, including an optional public census.

Use a local copy of sextuples.csv from paper 191 version 2 as the only argument.
The default mode checks the eleven stated indices. No network is used.
"""

from csv import DictReader
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from io import StringIO
from itertools import combinations
from math import isqrt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "quartic13"))
from orbit import outer, anchors

if not __debug__:
    raise RuntimeError("Enable assertion checks")

DIGEST = "d10995b7a9c7158d4530970ab25bce1da10957dc8c75fff2da132891b2ac6496"
vertices = tuple(range(7))


def cycles():
    for four in combinations(vertices, 4):
        for d in four[1:]:
            a = four[0]
            b, c = [i for i in four if i != a and i != d]
            yield (a, d, b, c), [x for x in range(1, 7) if x not in four]


CYCLES = list(cycles())


def integer(x):
    return x.numerator * x.denominator


def square(n):
    return n >= 0 and isqrt(n) ** 2 == n


def count(T):
    assert len(set(T)) == 7 and T[0] == 0
    roots = {}
    degenerate = False
    for i, j in combinations(vertices, 2):
        r = 1 + T[i] * T[j]
        assert square(integer(r))
        if not r:
            degenerate = True
        roots[i, j] = roots[j, i] = Q(isqrt(integer(r)), r.denominator)
    if degenerate:
        return None
    diff = {(i, j): integer(T[i] - T[j]) for i in vertices for j in vertices if i != j}
    # Each gamma element can be represented by an integer modulo squares.
    pairs = {}
    for x in range(1, 7):
        for i, j in combinations([a for a in vertices if a != x], 2):
            pairs[i, j, x] = pairs[j, i, x] = integer(roots[x, i] + roots[x, j])
    hits = {}
    for (a, d, b, c), marks in CYCLES:
        e = diff[b, a] * diff[b, d]
        f = diff[c, a] * diff[c, d]
        g = diff[b, d] * diff[c, d]
        span = (1, e, f, g, e * f, e * g, f * g, e * f * g)
        matches = []
        for x in marks:
            q = pairs[a, b, x] * pairs[b, d, x] * pairs[d, c, x] * pairs[c, a, x]
            if any(square(q * s) for s in span):
                matches.append(x)
        if matches:
            hits[(a, d, b, c)] = tuple(matches)
    return hits


def indices():
    common = {(0, 1, 2, 3): (4, 5, 6), (0, 2, 1, 3): (4, 5, 6), (0, 3, 1, 2): (4, 5, 6)}
    for h in range(3, 24, 2):
        rows = count((Q(0), *anchors, *outer(h)))
        if h >= 5:
            assert rows == common
        else:
            assert len(rows) == 5 and all(rows[t] == z for t, z in common.items())
        print("h", h, "hits by size", sorted(Counter(map(len, rows.values())).items()))


def census(fn):
    data = Path(fn).read_bytes()
    assert sha256(data).hexdigest() == DIGEST
    maximum = Counter()
    counts = Counter()
    omitted = []
    samples = Counter()
    records = []
    families = Counter()
    for i, row in enumerate(DictReader(StringIO(data.decode()))):
        label = row["id"]
        assert label == f"S{i:04d}"
        t = (Q(0), *map(Q, row["entries"].split()))
        hits = count(t)
        if hits is None:
            omitted.append(label)
            continue
        m = max(map(len, hits.values()), default=0)
        maximum[m] += 1
        counts.update((int(0 in c), len(z)) for c, z in hits.items())
        if m >= 2:
            samples[sum(len(z) >= 2 for z in hits.values())] += 1
        full = Counter(tuple(sorted(c)) for c, z in hits.items() if len(z) == 3)
        families[max(full.values(), default=0)] += 1
        records.append(
            f"{label} "
            + " ".join(
                "".join(map(str, c)) + "=" + "".join(map(str, z))
                for c, z in sorted(hits.items())
            )
        )
    print("full cycles on a common four-set", sorted(families.items()))
    print("zero radicand", omitted)
    print("maximum", sorted(maximum.items()))
    print(
        "nonempty cycles by presence of zero and multiplicity", sorted(counts.items())
    )
    print("counts of cycles with two or more matches", sorted(samples.items()))
    print("fingerprint", sha256(("\n".join(records) + "\n").encode()).hexdigest())


if __name__ == "__main__":
    indices()
    if len(sys.argv) > 1:
        census(sys.argv[1])
