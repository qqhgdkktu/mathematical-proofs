"""Check the separating example in fifteen.md at three scales, with a faulty repair."""

from collections import Counter
from itertools import combinations


def require(condition, message):
    if not condition:
        raise ValueError(message)


def table():
    # Index 0 is the full class. Blocks of a fixed label i occupy 2i-1 and 2i.
    p = (0, 1, 2, 4, 3, 5, 6, 7)
    def color(a, b):
        i, j = (a+1)//2, (b+1)//2
        if a % 2 == b % 2:
            return i ^ j
        return p[(p[i] + p[j]) % 8]
    return [tuple(color(a, b) for b in range(15)) for a in range(15)]


def check_tables(t):
    require(len(set(t)) == 15, 'merged rows')
    for i, row in enumerate(t):
        require(row[i] == 0, 'diagonal')
        require(row == tuple(r[i] for r in t), 'symmetry')
        require(Counter(row + (row[0],)) == dict.fromkeys(range(8), 2), 'weights')
    # Count the agreements directly for every ordered choice of paired indices.
    for i in range(1, 15):
        partner = i+1 if i % 2 else i-1
        others = set(range(1, 15)) - {i, partner}
        split = [r[i] != r[partner] for r in t]
        score = sum(1 + split[j] - sum(t[i][k] == t[j][k] for k in range(1, 15))
                    for j in others)
        require(score == 12 - split[i] - split[partner], 'score identity')
    require(any(len({t[i][k] for i in poles for k in cols}) == 8
                for poles in combinations(range(15), 2)
                for cols in combinations(range(15), 4)), 'no rainbow rectangle')


def construct(d, t):
    parts = [d] + [d//2]*14
    labels = [i for i, size in enumerate(parts) for _ in range(size)]
    free = [[j for j, k in enumerate(labels) if k == i] for i in range(15)]
    n = len(labels)
    edges = [bytearray([t[i][j] for j in labels] + [0]) for i in labels]
    edges.append(bytearray(n+1))
    for i, j in combinations(range(15), 2):
        c = t[i][j]
        if c:
            for _ in range(parts[i]*parts[j]//(8*d)):
                u, v = free[i].pop(), free[j].pop()
                edges[u][v] = edges[v][u] = 0
                edges[u][n] = edges[n][u] = edges[v][n] = edges[n][v] = c
    require(all(8*len(f) == s for f, s in zip(free, parts)), 'unused vertices')
    return edges


def balanced(edges, d):
    target = dict.fromkeys(range(8), d)
    return all(Counter(row[:i]+row[i+1:]) == target for i, row in enumerate(edges))


if __name__ == '__main__':
    t = table()
    check_tables(t)
    for d in (32, 64, 96):
        edges = construct(d, t)
        require(balanced(edges, d), 'degree failure')
        edges[0][-1] = edges[-1][0] = (edges[0][-1]+1) % 8
        require(not balanced(edges, d), 'missed corruption')
        print(d, 'balanced, single-edge corruption detected')
