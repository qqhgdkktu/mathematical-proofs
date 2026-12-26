"""Positive controls for the quartet sieve. The test data need not be Diophantine sextuples."""

from fractions import Fraction as Q
from math import prod
from random import Random

from quartets import allowed_classes, coeff, cut, filter_unique, masks, roots, split
from triples import square_class


def check():
    rng = Random(471888)
    count = 0
    for p in (2, 3, 5, 7, 11, 13, 31, 37, 43, 113, 179, 379, 503):
        for h in (-11, -3, -1, 0, 1, 3, 11):
            for d in (p, -p, 3, -7, 31, -13):
                z = Q(p) ** h * Q(53, 71)
                C = rng.choice([1, -3, p, -p, 2 * p])
                slopes = []
                for j in range(6):
                    a = Q(rng.randint(2, 89), rng.randint(2, 97)) * Q(p) ** (
                        h * (j % 3)
                    )
                    slopes.append(((C * (d if j < 2 else 1) * a * a - 1) / z, j < 2))
                slopes.sort()
                B, tag = zip(*slopes)
                if 0 in B or len(set(B)) < 6:
                    continue
                m = sum(1 << j for j in range(6) if tag[j])
                c, b, det = coeff(B)
                if d < 0:
                    assert m in (3, 48)
                if abs(d) == p:
                    assert any(q % p == 0 for q in masks(c, b, det)[m])
                    if p > 113:
                        assert filter_unique(m, c, b, det, p)
                table = allowed_classes(c, b, det, roots(c, b), p)
                assert (1 << square_class(d, p)) & (table[m] | 1)
                count += 1
    print("positive 4+2 controls", count)
    for k in range(1, 11):
        pp = [-1, 2, 3, 7, 53, 1213, 13, 17, 29, 59][:k]
        for _ in range(12):
            S = pp, [1 << j for j in range(k)], [0]
            vals = set(range(1 << k))
            for p in (2, 3, 5, 7, 11, 17, 31, 43):
                live = 1 | rng.randrange(256 if p == 2 else 16)
                S = cut(S, live, p)
                vals = {
                    m for m in vals if (1 << square_class(prod(split(m, pp)), p)) & live
                }
                _, K, reps = S
                from_cut = set(reps)
                for v in K:
                    from_cut |= {m ^ v for m in from_cut}
                assert vals == from_cut
    print("binary preimage checks", 10 * 12 * 8)


if __name__ == "__main__":
    check()
