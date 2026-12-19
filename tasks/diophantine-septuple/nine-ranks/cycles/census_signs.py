"""Audit the census directly on eight choices of signs for the four roots."""

from collections import Counter
import csv
from hashlib import sha256
from itertools import combinations, product
from pathlib import Path
import sys
from gmpy2 import mpq, isqrt, is_square

if not __debug__:
    raise RuntimeError("Enable assertion checks")


def sqroot(r):
    assert is_square(r.numerator) and is_square(r.denominator)
    return mpq(isqrt(r.numerator), isqrt(r.denominator))


def representative(r):
    return r.numerator * r.denominator


def match(c0, c1, c2, c3):
    return any(
        is_square(a * b * c * d)
        for a, b, c, d in (
            (c0[i], c1[j], c2[k], c3[i ^ j ^ k])
            for i, j, k in product([0, 1], repeat=3)
        )
    )


def direct(U):
    assert U[0] == 0 and len(U) == len(set(U)) == 7
    if any(1 + u * v == 0 for u, v in combinations(U, 2)):
        return None
    ids = range(7)
    marks = {}
    for x in range(1, 7):
        V = [j for j in ids if j != x]
        roots = {j: sqroot(1 + U[x] * U[j]) for j in V}
        edges = {}
        for i, j in combinations(V, 2):
            a, b = roots[i], roots[j]
            # Orient from a and d in the product so both leading signs cancel.
            # An even number of differences are used around a signed cycle.
            edges[i, j] = [representative(a + b), representative(a - b)]
            edges[j, i] = [edges[i, j][0], -edges[i, j][1]]
        for quad in combinations(V, 4):
            a = quad[0]
            for d in quad[1:]:
                b, c = [i for i in quad[1:] if i != d]
                if match(edges[a, b], edges[d, b], edges[d, c], edges[a, c]):
                    marks.setdefault((a, d, b, c), []).append(x)
    return marks


def certificate(fn):
    raw = Path(fn).read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "d10995b7a9c7158d4530970ab25bce1da10957dc8c75fff2da132891b2ac6496"
    )
    lines = []
    distribution = Counter()
    for data in csv.DictReader(raw.decode().splitlines()):
        masks = direct([mpq(0)] + list(map(mpq, data["entries"].split())))
        if masks is None:
            continue
        distribution[max(map(len, masks.values()), default=0)] += 1
        parts = [
            "".join(map(str, idx)) + "=" + "".join(map(str, masks[idx]))
            for idx in sorted(masks)
        ]
        lines.append(data["id"] + " " + " ".join(parts))
    print("maximum", sorted(distribution.items()))
    print("fingerprint", sha256(("\n".join(lines) + "\n").encode()).hexdigest())


if __name__ == "__main__":
    certificate(sys.argv[1])
