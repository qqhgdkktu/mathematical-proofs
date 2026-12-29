"""Independent column enumeration for the rank theorem. Python 3.10+.

Select one binary edge subset at a time by its four odd-degree vertices.
Compute dimension by counting elements in the generated subgroup. The
relaxed check uses no sign coherence for a low partition. The strict check
allows both orientations of either pair, including exchange of pairs.
"""
from itertools import combinations, product, permutations

V = range(4)
D = (1, 2, 4, 7)
E = tuple(combinations(V, 2))
PAIRS = tuple((e, tuple(i for i in V if i not in e)) for e in E[:3])


def dimension(*generators):
    span = {0}
    for x in generators:
        span |= {x ^ y for y in span}
    return len(span).bit_length() - 1


def pairdim(*rows):
    return dimension(*(16 * x + y for x, y in rows))


def column(bit, delta):
    odd = tuple((d ^ delta) >> bit & 1 for d in D)
    return [v for v in product((0, 1), repeat=6)
            if tuple(sum(v[k] for k, e in enumerate(E) if i in e) % 2
                     for i in V) == odd]


def check(delta):
    columns = [column(b, delta) for b in range(4 if delta == 8 else 3)]
    assert all(len(c) == 8 for c in columns)
    totals = [[], []]
    relaxed, largest, raw = [], [], []
    for choice in product(*columns):
        g = [[0] * 4 for _ in V]
        for (i, j), bits in zip(E, zip(*choice)):
            g[j][i] = g[i][j] = sum(v << k for k, v in enumerate(bits))
        singles = [max(2, dimension(D[i], *g[i])) for i in V]
        costs, partitions, coherent = [], [], []
        for left, right in PAIRS:
            dims, faces = [], []
            for (i, j), (k, l) in ((left, right), (right, left)):
                p = D[i] ^ D[j]
                u, v = D[i] ^ g[i][j], D[j] ^ g[i][j]
                w, z = D[k] ^ g[k][l], D[l] ^ g[k][l]
                a = pairdim((u, v), (g[i][k], g[j][k]), (g[i][l], g[j][l]))
                b = pairdim((u, p), (g[i][k], w), (g[i][l], z), (D[i], u))
                dims.append(dimension(p, u, w))
                ratio = dimension(p, g[i][k] ^ g[j][k])
                extras = 4 + bool(delta) + max(1 + bool(delta), ratio)
                faces.append(2 * (singles[i] + singles[j] + 4 + a + b) + extras)
            assert dims[0] == dims[1]
            partitions.append(dims[0])
            costs.append(faces)
            coherent.append(any(
                delta != D[i] ^ D[j] and g[i][j] == D[i] and
                g[i][k] == delta and not g[j][k]
                for x, y in ((left, right), (right, left))
                for i, j in permutations(x) for k in y))
        # Even allowing any number of rank-one partitions is enough for 192.
        raw.append(sum(sum(pair) + 2 * bound
                       for pair, bound in zip(costs, partitions)))
        for low in [None] + [n for n, d in enumerate(partitions) if d == 1]:
            values = [cost + max(1 if n == low else 2, partitions[n])
                      for n, pair in enumerate(costs) for cost in pair]
            relaxed.append(sum(values))
            if low is not None and not coherent[low]:
                continue
            totals[low is not None].append(sum(values))
            largest.append(max(values))
    assert min(raw) == min(relaxed)
    return min(relaxed), min(totals[0]), min(totals[1]), min(largest)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print("delta | relaxed sum | no low | one low | min of largest")
    for d, ref in [(0, (192, 194, 192, 35)), (1, (222, 224, 226, 39)),
                   (3, (222, 224, 240, 40)), (8, (240, 242, 240, 43))]:
        result = check(d)
        print(d, *result)
        assert result == ref
