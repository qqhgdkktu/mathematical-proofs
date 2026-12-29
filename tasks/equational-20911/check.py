"""Finite diagnostics for the translation-group argument, using Python 3."""
from itertools import permutations


def require(condition):
    if not condition:
        raise ValueError("failed consistency check")


def loops(n):
    """Enumerate all reduced Latin squares of order n, with identity 0."""
    rows = [tuple(range(n))]

    def grow():
        i = len(rows)
        if i == n:
            yield tuple(rows)
            return
        for tail in permutations(j for j in range(n) if j != i):
            candidate = (i,) + tail
            if all(a != b for row in rows for a, b in zip(row, candidate)):
                rows.append(candidate)
                yield from grow()
                rows.pop()

    yield from grow()


def check_conversion():
    sizes = []
    for n in range(1, 6):
        count = 0
        for loop in loops(n):
            count += 1
            points = range(n)

            def magma(z, x):
                return loop[x].index(z)

            # M is left translation by 0 in the magma. T is the
            # left-inverse map of the loop, obtained directly by search.
            m = [magma(0, x) for x in points]
            t = [next(z for z in points if loop[z][x] == 0) for x in points]
            require(all(m[t[x]] == t[m[x]] == x for x in points))
            model = True
            for x in points:
                for z in points:
                    r2 = magma(magma(z, x), x)
                    local = all(magma(magma(y, y), magma(r2, z)) == x
                                for y in points)
                    require(local == (r2 == loop[z][t[x]]))
                    model &= local
            require(model == (n == 1))
        sizes.append(count)
    require(sizes == [1, 1, 1, 4, 56])
    print("Reduced Latin squares of orders 1 to 5:", sizes)


def check_diagonal():
    """Test both diagonal arguments using A5 with conjugations from S5."""
    symmetric = list(permutations(range(5)))
    identity = tuple(range(5))
    even = [p for p in symmetric
            if sum(p[i] > p[j] for i in range(5) for j in range(i)) % 2 == 0]
    mul = {(p, q): tuple(p[i] for i in q) for p in symmetric for q in symmetric}
    inv = {p: tuple(p.index(i) for i in range(5)) for p in symmetric}
    involutions = {p for p in even if p != identity and p == inv[p]}
    require(len(even) == 60 and len(involutions) == 15)
    passed = {y: set() for y in involutions}
    tried = 0
    for g in symmetric:
        image = {h: mul[mul[g, h], inv[g]] for h in even}
        defect = [mul[inv[h], image[h]] for h in even]
        for y in involutions:
            if all(mul[d, y] in involutions for d in defect):
                passed[y].add(g)

        # A misdirected axis must cause a repeated entry in the triple
        # for every h. Reject each possibility by finding a witness h.
        for a in even:
            if a == identity:
                continue
            require(any(len({mul[image[h], a], inv[h], identity}) == 3
                        for h in even))
            require(any(len({a, inv[h], image[h]}) == 3 for h in even))
            tried += 2
    require(all(good == {identity, y} for y, good in passed.items()))
    print("A5, k = 2: 15 involutions, 120 conjugations each, 2 survivors each")
    print("A5, k >= 3: misdirected-axis cases excluded:", tried)


if __name__ == "__main__":
    check_conversion()
    check_diagonal()
