"""Exhaust the nine-team quotient and two arbitrary exceptions. Python 3.10+."""

from collections import Counter
from itertools import permutations, product

N = 9
V = tuple(range(N))
CIRCLES = [(0,) + p for p in permutations(V[1:]) if p[0] < p[-1]]


def check(ok):
    if not ok:
        raise ArithmeticError("nine-team certificate failed")


def pairings(left):
    if not left:
        yield ()
        return
    for i in range(1, len(left)):
        for more in pairings(left[1:i] + left[i + 1:]):
            yield ((left[0], left[i]),) + more


def transport(m, p):
    return tuple(sorted((min(p[i], p[j]), max(p[i], p[j])) for i, j in m))


def connected(m):
    # Edges of m and their translate by one in the standard cyclic order.
    edges = m + transport(m, V[1:] + (0,))
    seen = {0}
    while True:
        old = len(seen)
        for i, j in edges:
            if i in seen or j in seen:
                seen.update((i, j))
        if old == len(seen):
            return old == N


def representatives(first, candidates):
    # The first matching misses 0 and pairs 1 with 2. Fix 0,1,2.
    seen = set()
    for g in candidates:
        if set(first).intersection(g) or g in seen:
            continue
        for pairs in permutations(first[1:]):
            for flips in product((False, True), repeat=3):
                p = (0, 1, 2) + sum(
                    (e[::-1] if flip else e for e, flip in zip(pairs, flips)), ()
                )
                seen.add(transport(g, p))
        yield g


def subcounts(edges):
    # Number of subsets of actual matching edges with each incidence vector.
    counts = Counter({(0,) * N: 1})
    for i, j in edges:
        extra = Counter()
        for v, w in counts.items():
            a = list(v)
            a[i] += 1
            a[j] += 1
            extra[tuple(a)] += w
        counts.update(extra)
    return counts


def two_colours(f, g):
    # Missing teams 0 and 1. Each of these has one residual internal edge.
    edges = f + g + ((0, 0), (1, 1))
    caps = (3,) * 8 + (1, 1)
    for r in product(*(range(c + 1) for c in caps)):
        degree = [0] * N
        for (i, j), a in zip(edges, r):
            degree[i] += a
            degree[j] += a
        if degree == [2] + [3] * 8:
            a = tuple(e for e, k in zip(edges, r) for _ in range(k))
            b = tuple(e for e, k, c in zip(edges, r, caps) for _ in range(c - k))
            check(len(a) == len(b) == 13)
            yield subcounts(a) + subcounts(b)


def repair_mask(f, g, both):
    profiles = list(two_colours(f, g))
    check(profiles)
    allowed = 0
    sides = [s for s in product((0, 1), repeat=N) if sum(s) and sum(s) % 2 == 0]
    for i, order in enumerate(CIRCLES):
        if not (both >> i) & 1:
            continue
        succ = dict(zip(order, order[1:] + (0,)))
        totals = [0] * len(profiles)
        for s in sides:
            v = tuple(2 * s[x] + s[succ[x]] for x in V)
            ways = 3 ** (v.count(0) + v.count(3))
            for j, profile in enumerate(profiles):
                totals[j] += ways * profile.get(v, 0)
        if max(totals) < 3**N:
            allowed |= 1 << i
    return allowed, len(profiles)


def main():
    families = [list(pairings(V[:i] + V[i + 1:])) for i in V]
    first = families[0][0]
    masks = {m: 0 for row in families for m in row}
    good = [m for m in masks if connected(m)]
    check((len(masks), len(CIRCLES), len(good)) == (945, 20160, 432))
    for j, order in enumerate(CIRCLES):
        bit = 1 << j
        for m in good:
            masks[transport(m, order)] |= bit
    codes = {m: sum(1 << (N * a + b) for a, b in m) for m in masks}
    choices = [[(codes[m], masks[m]) for m in row] for row in families]

    def complete(h, used, circles):
        if h == N:
            yield circles
            return
        for edges, keep in choices[h]:
            if not used & edges:
                yield from complete(h + 1, used | edges, circles & keep)

    results = []
    for second in representatives(first, families[1]):
        both = masks[first] & masks[second]
        robust, count = repair_mask(first, second, both)
        histogram = Counter(
            (v.bit_count(), (v & robust).bit_count())
            for v in complete(2, codes[first] | codes[second], both)
        )
        line = (count, sum(histogram.values()), min(x for x, _ in histogram),
                max(x for x, _ in histogram), min(y for _, y in histogram))
        print(second, line, flush=True)
        results.append(line)
    check(len(results) == 3 and sum(r[1] for r in results) == 509776)
    check(min(r[2] for r in results) == 6 and max(r[3] for r in results) == 432)
    check(min(r[4] for r in results) == 5)


if __name__ == "__main__":
    main()
