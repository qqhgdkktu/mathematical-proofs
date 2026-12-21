"""A bad initial coloring that requires touching a good vertex at degree 73.

This is an obstruction to a restricted repair rule, not to the conjecture.
Verify every vertex and every nontrivial change confined to the two bad
centers. All vertex and color indices start at zero.
"""

from itertools import product

BASE = [
    {1, 2, 3, 4, 5}, {0, 2, 3, 4, 5}, {6, 8, 9, 11, 12},
    {5, 6, 8, 9, 12}, {2, 3, 7, 8, 10}, {1, 4, 6, 11, 12},
    {0, 1, 7, 9, 10}, {2, 5, 6, 8, 9}, {3, 4, 7, 10, 12},
    {0, 1, 7, 10, 11}, {0, 6, 7, 11, 12}, {2, 4, 5, 9, 10},
    {0, 1, 3, 8, 11},
]
LABELS = (0,)*6 + (1,)*3 + (2,)*4


def satellite(v, i):
    return 13 + 68*v + i % 68


def construct():
    colors = list(LABELS)
    graph = [row | {satellite(v, i) for i in range(68)}
             for v, row in enumerate(BASE)]
    for v, row in enumerate(BASE):
        for i in range(68):
            assert len(colors) == len(graph) == satellite(v,i)
            colors.append((LABELS[v]+(0,0,1,2)[i%4])%3)
            private = {satellite(v,j) for j in range(68) if i != j}
            cross = {satellite(w, i+2*(LABELS[v] == LABELS[w])) for w in row}
            graph.append({v} | private | cross)
    return graph, colors


def check():
    g, colors = construct()
    assert len(g) == len(colors) == 897
    incoming = [0]*len(g)
    for v, row in enumerate(g):
        assert len(row) == 73 and v not in row
        for w in row:
            incoming[w] += 1
    assert set(incoming) == {73}

    def counts(v, c):
        return sum(colors[w] == c for w in g[v])

    def bad():
        return {v for v in range(len(g)) if counts(v,colors[v]) >= 37}

    assert bad() == {0,1}
    assert [counts(v,colors[v]) for v in (0,1,6,9)] == [39,39,35,36]
    assert all([counts(v,c) for c in range(3)] == [39,17,17] for v in (0,1))
    assert max(counts(v,colors[v]) for v in range(13,len(g))) == 34
    assert {0,1} <= g[6] & g[9]
    # Even guards without a goodness requirement cannot witness T00.
    assert all(counts(y, 1) <= 35 for y in range(len(g))
               if colors[y] == 1 and g[y] & {0,1})
    for i, j in product(range(3),repeat=2):
        colors[0],colors[1] = i,j
        remaining = bad()
        assert remaining
        if 2 in (i,j):
            assert 9 in remaining
        if (i,j) == (1,1):
            assert 6 in remaining
        if sorted([i,j]) == [0,1]:
            assert remaining == {0 if i == 0 else 1}
    print("897 vertices, degree 73, only 0 and 1 bad. Both solo repairs work.")
    print("Every one of the nine assignments on {0,1} leaves a violation.")
    colors[:2] = [1,1]
    # Demonstrate an explicit repair once a third center is allowed to move.
    for c in (0,2):
        colors[6] = c
        if not bad():
            print("A full coloring changes 0 and 1 to 1, and 6 to", c)
            return
    raise AssertionError("The proposed three-site repair did not work")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check()
