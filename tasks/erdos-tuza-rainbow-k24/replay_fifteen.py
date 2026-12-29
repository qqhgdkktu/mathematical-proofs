"""Alternative replay using pairs of permutations and all 105 matchings.

The full column comes last. Indices 0,...,13 now stand for the paired
columns, and the distinguished member of the first pair is at index 0.
No data or generated lists are read from the C++ check.
"""
from functools import lru_cache
from itertools import combinations_with_replacement, permutations, product

C = range(8)
J = range(14)
EDGE = [[0 if a == b else 1 << (8 * min(a, b) + max(a, b)) for b in C] for a in C]


def matchings(remaining):
    if not remaining:
        yield 0
        return
    a = min(remaining)
    for b in remaining - {a}:
        for rest in matchings(remaining - {a, b}):
            yield EDGE[a][b] | rest


MATCH = tuple(matchings(set(C)))


@lru_cache(maxsize=100000)
def safe(graph):
    return not any(graph & m == m for m in MATCH)


def support(u, v):
    result = 0
    for a, b in zip(u, v):
        result |= EDGE[a][b]
    return result


def patterns():
    # Doubling the full column gives a bipartite graph of degree two.
    # Alternating around each cycle decomposes it into two permutations.
    perms = []
    for p in permutations(C):
        if p[0] == 1 and all(p[c] != c for c in C):
            graph = support(C, p)
            if safe(graph):
                perms.append((p, graph))
    return {tuple(bytes(sorted((p[i], q[i]))) for i in range(1, 8))
            for (p, g), (q, h) in combinations_with_replacement(perms, 2)
            if safe(g | h)}


def orient(pair):
    return {pair, pair[::-1]}


def anchors(pool):
    # Mark whole orbits, leaving the first two positions in their given order.
    left = {(first,) + row[1:] for row in pool for first in orient(row[0])}
    while left:
        row = min(left)
        orbit = set()
        for tail in permutations(range(2, 8)):
            p = (0, 1) + tail
            parts = [None] * 7
            for i, block in enumerate(row, 1):
                pair = bytes(p[x] for x in block)
                parts[p[i]-1] = pair if i == 1 else min(orient(pair))
            orbit.add(tuple(parts))
        if not orbit <= left:
            raise ValueError("orbit overlap or missing row")
        left -= orbit
        yield b''.join(row) + bytes([1])


def words(pool, group):
    # Relabel the complete pattern before restoring the orientations.
    p = list(C)
    p[1], p[group] = group, 1
    for row in pool:
        blocks = [orient(bytes(p[x] for x in row[p[i]-1])) for i in range(1, 8)]
        for order in product(*blocks):
            yield b''.join(order) + bytes([group])


def splits(row):
    return sum(a != b for a, b in zip(row[:14:2], row[1:14:2]))


def occurrences(row):
    return sum(1 << (8*j + row[j]) for j in J)


def options(a, group, pool):
    # The bit intersection counts equal letters in the fourteen ordinary columns.
    bound = splits(a)
    anchor = occurrences(a)
    for b, level, bits in pool:
        if level > bound:
            continue
        value = 1 + (b[0] != b[1]) - (anchor & bits).bit_count()
        if value > 0 and safe(support(a, b)):
            for i in (2*group-2, 2*group-1):
                if a[i] == b[0]:
                    yield i, b, value, bits


def pack(entries, seen, twice):
    # Process one index at a time, including the choice of skipping it.
    best = 0
    while entries:
        i, choices = entries[0]
        entries = entries[1:]
        for b, value, bits in choices:
            if bits & twice:
                continue
            full = twice | (seen & bits)
            rest = []
            for j, others in entries:
                possible = [(c, w, t) for c, w, t in others
                            if c[i] == b[j] and not (t & full) and safe(support(b, c))]
                if possible:
                    rest.append((j, possible))
            best = max(best, value + pack(rest, seen | bits, full))
    return best


def main():
    if len(set(MATCH)) != 105:
        raise ValueError("matchings")
    pool = patterns()
    base = list(anchors(pool))
    print("pair patterns", len(pool), "rooted representatives", len(base))
    table = {a: {i: [] for i in range(2, 14)} for a in base}
    for g in range(2, 8):
        rows = list(words(pool, g))
        if len(set(rows)) != len(rows) or len(rows) != 175936:
            raise ValueError("word count")
        data = [(b, splits(b), occurrences(b)) for b in rows]
        for a in base:
            for i, b, value, bits in options(a, g, data):
                table[a][i].append((b, value, bits))
    if len(pool) != 8730 or len(base) != 52:
        raise ValueError('incomplete representatives')
    for a in base:
        entries = sorted(table[a].items(), key=lambda item: len(item[1]))
        best = pack(entries, occurrences(a), 0)
        print(''.join(map(str, a[-1:] + a[:-1])), sum(len(v) for i, v in entries), best)
        if best >= 10:
            raise ValueError("unexcluded anchor")


if __name__ == '__main__':
    main()
