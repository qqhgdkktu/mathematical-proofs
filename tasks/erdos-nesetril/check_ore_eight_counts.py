"""Audit the two profile counts by generating functions, without clique search."""
from functools import cache
from itertools import combinations, permutations, product


@cache
def columns(rows):
    # A row (d, r) has host degree d and r remaining incidences.
    degree, capacity = zip(*rows)
    allowed = [s for k in range(2, len(rows) + 1)
               for s in combinations(range(len(rows)), k)
               if all(degree[i] + k <= 8 for i in s)]

    @cache
    def coefficient(i, remaining):
        if not i:
            return 1  # Use a singleton for each remaining incidence.
        total = coefficient(i - 1, remaining)
        s = allowed[i - 1]
        if all(remaining[j] for j in s):
            reduced = tuple(r - (j in s) for j, r in enumerate(remaining))
            total += coefficient(i, reduced)
        return total

    answer = coefficient(len(allowed), capacity)
    coefficient.cache_clear()
    return answer


pairs = list(combinations(range(6), 2))


def count(degree, budget, regular):
    bases = profiles = 0
    for m in range(budget + 1):
        for edges in combinations(pairs, m):
            if any(degree[i] + degree[j] > 8 for i, j in edges):
                continue
            rows = tuple(sorted((d, d - 1 - sum(i in e for e in edges))
                                for i, d in enumerate(degree)))
            if any(r < 0 for _, r in rows):
                continue
            # In the regular case weight each labeled graph by its stabilizer.
            weight = 1
            if regular:
                weight = 0
                for a, b in product(permutations(range(3)), permutations(range(3, 6))):
                    p = a + b
                    if all(tuple(sorted((p[i], p[j]))) in edges for i, j in edges):
                        weight += 1
            bases += weight
            profiles += weight * columns(rows)
    return bases, profiles


def totals():
    results = [count(tuple(d - i for d, i in zip((3, 3, 3, 3, 5, 5), losses)),
                     2 - sum(losses), False)
               for losses in product(range(3), repeat=6) if sum(losses) <= 2]
    special = tuple(map(sum, zip(*results)))
    b, p = count((4,) * 6, 4, True)
    if b % 36 or p % 36:
        raise RuntimeError("nonintegral orbit count")
    regular = b // 36 + 1, p // 36 + columns(((4, 2),) + ((4, 3),) * 4)
    if (special, regular) != ((217, 2308340), (110, 4478779)):
        raise RuntimeError((special, regular))
    print("Bases and profiles:", special, regular)


def boundary():
    for a, b in product(range(2, 7), repeat=2):
        if a + b <= 8 and 1 + (a - 2)*(8 - a) + (b - 2)*(8 - b) > 17:
            raise RuntimeError((a, b))
    edges = [e for e in combinations(range(10), 2)
             if (e[0]//2 - e[1]//2) % 5 in (1, 4)]
    if len(edges) != 20 or any(sum(i in e for e in edges) != 4 for i in range(10)):
        raise RuntimeError("incorrect blow-up")
    for e, f in combinations(edges, 2):
        if not any(tuple(sorted(pair)) in edges for pair in product(e, f)):
            raise RuntimeError((e, f))


if __name__ == "__main__":
    boundary()
    totals()
