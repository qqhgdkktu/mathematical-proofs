"""Twenty-one genus-two filters. Check abstract square-class partitions and the six-block design."""

from collections import Counter
from itertools import combinations as choose

import threshold as th

I = set(range(6))
ANCHORS = [(1, 2), (0, 3), (3, 4), (2, 5), (1, 5), (0, 4)]


def design():
    for H in choose(sorted(I), 4):
        yield H[0], 6, H[1:]  # index 6 is the constant; F_6=1, t_6=0
    for m, (a, b) in enumerate(ANCHORS):
        yield a, b, tuple(sorted(I - {a, b, m}))


def accepts(L, a, b, T):
    # Independent class labels are basis vectors, except for label 0.
    return L[a] == L[b] and all(
        n % 2 == 0 for x, n in Counter(L[j] for j in (b, *T)).items() if x
    )


def verify():
    tests = list(design())
    assert len({tuple(sorted((a, b, *T))) for a, b, T in tests}) == 21
    for H in choose(range(7), 5):
        L = [
            0 if j == 6 or (6 in H and j in H) else 1 if j in H else j + 2
            for j in range(7)
        ]
        assert th.score(L[:6], set()) > 114
        # The lower bound concerns support, not exclusivity of accidental hits.
    for n in (2, 3):
        counts = []
        for X in choose(sorted(I), n):
            if n == 3 and 0 not in X:
                continue
            compatible = [
                m
                for m, (a, b) in enumerate(ANCHORS)
                if (
                    (not {a, b, m}.intersection(X))
                    if n == 2
                    else (a in X) == (b in X) != (m in X)
                )
            ]
            assert compatible
            counts.append(len(compatible))
        print("splits", n, 6 - n, dict(Counter(counts)))
    seen = 0
    for seq in th.patterns():
        L = seq[1:] + (0,)
        hit = any(accepts(L, *test) for test in tests)
        for fixed in (set(), {0, 5}):
            if th.score(L[:6], fixed) > 114:
                seen += 1
                assert hit
    print("patterns", 877, "fixed-edge cases", 2, "above 114 (with multiplicity)", seen)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    verify()
