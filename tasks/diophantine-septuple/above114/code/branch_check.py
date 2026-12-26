"""A second check of the inclusive cover, scoring markings directly."""

from collections import Counter
from itertools import combinations as choose
from universal21 import rows
from threshold import patterns


def count(L, zero_pair):
    def entry(a, b):
        if 6 in (a, b):
            return L[min(a, b)]
        return None if {a, b} == zero_pair else 0

    def passes(a, b, h):
        x, y = entry(a, h), entry(b, h)
        return x == y or None in (x, y)

    return sum(
        entry(a, b) in (0, None) and passes(a, b, u) and passes(a, b, v)
        for a, b in choose(range(7), 2)
        for u, v in choose(sorted(set(range(7)) - {a, b}), 2)
    )


def hits(L):
    # Choose the first anchor as numerator unless the denominator vanishes.
    # Odd labels need to cancel pairwise, with zero factors handled separately.
    for H, pair in zip(choose(range(7), 5), rows.split(), strict=True):
        a, b = map(int, pair)
        if L[b] is None:
            a, b = b, a
        T = set(H) - {a, b}
        if L[a] is not None and L[a] != L[b]:
            continue
        four = [L[j] for j in (*T, b)]
        if None in four or not any(n % 2 for n in Counter(four).values()):
            return True
    return False


def verify():
    seen = set()
    above = Counter()
    for pat in patterns():
        F = pat[1:] + (0,)
        for k in range(-1, 6):
            J = list(F)
            if k >= 0:
                J[k] = None
            # Recode classes by first appearance starting with the constant.
            table = {0: 0, None: None}
            labels = tuple(table.setdefault(i, len(table)) for i in J)
            if labels in seen:
                continue
            seen.add(labels)
            for pair in (set(), {0, 5}):
                n = count(labels, pair)
                if n > 114:
                    above[k >= 0, bool(pair)] += 1
                    assert hits(labels), (labels, pair, n)
    assert len(seen) == 877 + 6 * 203
    print("partitions", len(seen), "direct score tests", 2 * len(seen))
    print("above by (new zero, old zero)", dict(above))


if __name__ == "__main__":
    verify()
