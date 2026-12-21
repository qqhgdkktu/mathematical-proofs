"""Small-degree tests of the sequential repair and the obstruction witnesses.

Exhaustive colorings on selected circulants, plus two targeted cases. At every reachable state try
every next bad center and every legal alternative. No induction or numerical
bound for degree 73 depends on these tests.
"""

from collections import Counter
from itertools import combinations, product

from obstruction import BASE, LABELS


def run(graph, colors, h, tally):
    n = len(graph)
    k = len(graph[0])
    s = k//2
    assert k == 2*s+1
    assert all(len(row) == k and i not in row for i, row in enumerate(graph))
    bad = frozenset(i for i, row in enumerate(graph)
                    if sum(colors[j]==colors[i] for j in row) > s)
    tally["colorings"] += 1
    if not bad:
        return
    if any(sum(colors[j]==c for j in graph[x]) >= s+1-h
           for x in bad for c in range(3) if c != colors[x]):
        tally["D"] += 1
        return
    if any(len(row & bad) > h for row in graph):
        tally["U after excluding D"] += 1
        return
    tally["nonempty admissible starts"] += 1
    good = set(range(n)) - bad
    seen = set()

    def visit(now):
        if now in seen:
            return
        seen.add(now)
        tally["states"] += 1
        remaining = [v for v in bad if now[v] == colors[v]]
        for y in set(range(n))-set(remaining):
            assert sum(now[w]==now[y] for w in graph[y]) <= s
        if not remaining:
            tally["successful terminal states"] += 1
        for x in remaining:
            a = colors[x]
            blocks = []
            for c in ((a+1)%3, (a+2)%3):
                nxt = now[:x]+(c,)+now[x+1:]
                guards = [v for v in good if now[v] == c and x in graph[v]
                          and sum(nxt[w]==c for w in graph[v]) > s]
                if not guards:
                    visit(nxt)
                    continue
                y = guards[0]
                helpers = {w for w in bad & graph[y] if now[w]==c and colors[w]!=c}
                assert x not in helpers and len(helpers) < h
                assert sum(colors[w]==c for w in graph[y]-helpers-{x}) >= s-len(helpers)
                blocks.append((y, helpers))
            if len(blocks) == 2:
                (y, left), (z, right) = blocks
                assert len({x,y,z} | left | right) == 3+len(left)+len(right)
                tally["T later" if left or right else "T00"] += 1
    visit(colors)


def check():
    tally = Counter()
    # Directed circulants, including oppositely directed pairs and complete digraphs.
    for n, k, h in [(4,3,1), (5,3,1), (6,3,1), (7,3,1), (7,5,2),
                    (8,5,2), (9,7,3)]:
        for offsets in combinations(range(1,n), k):
            g = [frozenset((i+j)%n for j in offsets) for i in range(n)]
            tally["graphs"] += 1
            for colors in product(range(3), repeat=n):
                run(g, colors, h, tally)
    initial_block = [
        {1,2,3,4,5}, {0,2,3,4,5}, {6,8,9,11,12}, {4,6,9,11,12},
        {3,7,8,9,12}, {2,6,7,10,12}, {0,1,7,8,10}, {1,4,5,6,10},
        {0,2,3,5,11}, {0,1,7,10,11}, {0,5,6,8,9}, {2,3,8,10,12},
        {1,4,7,9,11},
    ]
    assert tally["colorings"] == 360450
    for g in (initial_block, BASE):
        assert all(sum(x in row for row in g) == 5 for x in range(13))
        tally["graphs"] += 1
        run(g, LABELS, 2, tally)
    for name in ("D","U after excluding D","T00","T later","successful terminal states"):
        assert tally[name], name
    print(dict(tally))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check()
