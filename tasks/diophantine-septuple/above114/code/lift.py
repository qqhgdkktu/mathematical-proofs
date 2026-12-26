"""Reconstruct an actual rational point of (6) for every recorded witness."""

import sys

from examples import Counter, Q, choose, csv, prod, root, rows, square
from universal21 import rows as designation


def verify():
    catalogue = dict(rows())
    test = []
    for H, pair in zip(choose(range(7), 5), designation.split(), strict=True):
        a, b = map(int, pair)
        test.append((a, b, sorted(set(H) - {a, b})))
    used = Counter()
    for r in csv.DictReader(open(sys.argv[2])):
        t = catalogue[r["id"]] + (Q(0),)
        z = Q(r["z"])
        F = [1 + u * z for u in t]
        S = {j for j, f in enumerate(F) if square(f)}
        for j, (a, b, T) in enumerate(test):
            if not F[b]:
                a, b = b, a
            if (a in S) != (b in S) and F[a]:
                continue
            if not square(F[a] * F[b]):
                continue
            if not square(F[b] * prod(F[i] for i in T)):
                continue
            u = root(F[a] / F[b])
            v = root(F[b] * prod(F[i] for i in T)) * (t[b] * u * u - t[a]) ** 2
            assert v * v == (t[b] - t[a]) * prod(
                (t[b] - t[k]) * u * u + t[k] - t[a] for k in T
            )
            assert z == (1 - u * u) / (t[b] * u * u - t[a])
            used[(int(r["score"]), j)] += 1
            break
        else:
            raise AssertionError(r)
    print(
        sum(used.values()),
        len({j for n, j in used}),
        sum(v for (n, j), v in used.items() if n == 117),
    )


if __name__ == "__main__":
    verify()
