"""Reproduce the exact and numerical checks for shared.pdf."""

import os

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[name] = "1"
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb

import identities
import transition

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def finite():
    # Bound on every coefficient in the proof of (20).
    for m in range(1, 8):
        for row in product((Q(0), Q(1, 5), Q(1, 2), Q(1)), repeat=m):
            coeff = [Q(1)]
            for p in row:
                a, b = (1 - p) ** 2, p * (1 - p)
                coeff = [
                    a * x + b * y for x, y in zip(coeff + [0], [0] + coeff, strict=True)
                ]
            for j, c in enumerate(coeff):
                assert c <= Q(comb(m, j), comb(2 * m, j))
    print("PASS small-grid checks for symmetric compression through m=7")
    # Exhaust all choices of one forbidden matching on every 2 by 2
    # subgraph of K_3,3. Test that independent matchings are exactly
    # those with no forbidden two-edge restriction.
    pairs = list(combinations(range(3), 2))
    match = [set(enumerate(p)) for p in permutations(range(3))]
    maximum = 0
    for bits in product((0, 1), repeat=9):
        bad = []
        for ((i, j), (k, l)), bit in zip(product(pairs, repeat=2), bits, strict=True):
            bad.append({(i, l), (j, k)} if bit else {(i, k), (j, l)})
        kept = [p for p in match if not any(F <= p for F in bad)]
        maximum = max(maximum, len(kept))
        for left, right in product(pairs, repeat=2):
            realized = {
                tuple(sorted((i, j) for i, j in p if i in left and j in right))
                for p in kept
            }
            assert sum(len(h) == 2 for h in realized) <= 1
    assert maximum == 3
    print("PASS all 512 patterns of forbidden matchings on the 3 by 3 bipartite graph")


if __name__ == "__main__":
    identities.pauli()
    identities.constants()
    identities.four()
    transition.certificate()
    finite()
    import dense

    dense.run()
    print("PASS shared")
