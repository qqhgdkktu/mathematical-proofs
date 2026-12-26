"""Possible scores after the unequal-class sieve. These sets give upper bounds."""

from collections import Counter

import threshold as th


def spectrum():
    all0 = set()
    exact = set()
    full = set()
    fixed = set()
    for seq in th.patterns():
        a = seq[1:]
        blocks = sorted(Counter(a).values())
        if blocks == [3, 3]:
            continue
        n = th.score(a, set())
        if n > 114:
            all0.add(n)
            if blocks != [2, 4]:
                exact.add(n)
                if any(c % 2 for c in blocks):
                    full.add(n)
        if blocks == [2, 4]:
            if not (a[0] == a[5] and a.count(a[0]) == 2):
                continue
        z = th.score(a, {0, 5})
        if z > 114:
            fixed.add(z)
    print("ordinary rows", sorted(all0))
    print("complete split sieve", sorted(exact))
    print("with full sextic list", sorted(full))
    print("S4133", sorted(fixed))


if __name__ == "__main__":
    spectrum()
