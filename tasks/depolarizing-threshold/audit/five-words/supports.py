from itertools import combinations_with_replacement, combinations, permutations, product
from collections import defaultdict
from flint import fmpz_mat


def bits(i):
    return tuple((i >> j) & 1 for j in range(5))


vb = list(map(bits, range(32)))


def reps():
    def permute(c, perm):
        value = sum(((c >> j) & 1) << i for i, j in enumerate(perm))
        return value if value < 16 else value ^ 31

    acts = [[permute(c, perm) for c in range(16)] for perm in permutations(range(5))]
    for cols in combinations_with_replacement(range(1, 16), 5):
        rows = tuple(
            sum(((c >> i) & 1) << j for j, c in enumerate(cols)) for i in range(5)
        )
        if len(set(rows)) < 5:
            continue
        if any(tuple(sorted(p[c] for c in cols)) < cols for p in acts):
            continue
        yield cols, rows


def sectors(cols, words):
    M = fmpz_mat([bits(i) for i in words[:-1]]).hnf().tolist()

    def label(d):
        x = list(d)
        for row in M:
            if not any(row):
                continue
            j = next(i for i, s in enumerate(row) if s)
            f = x[j] // row[j]
            x = [v - f * w for v, w in zip(x, row)]
        return tuple(x)

    row = list(map(bits, range(32)))
    t = defaultdict(list)
    labels = {x: label(x) for x in product(range(-1, 2), repeat=5)}
    for i, x in enumerate(row):
        t[labels[x]].append(i)
    use = {}
    cells = {}
    ops = {}
    for q in t:
        k = min(
            tuple(
                sum((x >> j) & 1 for j, c in enumerate(cols) if c == a)
                for a in sorted(set(cols))
            )
            for x in t[q]
        )
        if k in use:
            continue
        use[k] = q
        parts = defaultdict(int)
        for i, c in enumerate(cols):
            parts[c, tuple((v >> i) & 1 for v in t[q])] |= 1 << i
        cells[q] = tuple(parts.values())
        ops[q] = defaultdict(list)
    for i, x in enumerate(row):
        for j, y in enumerate(row):
            q = labels[tuple(v - w for v, w in zip(x, y))]
            if q not in ops or i == j == 0:
                continue
            sig = tuple((u & m).bit_count() for m in cells[q] for u in (i, j, i & j))
            ops[q][sig].append((i, j))
    for q in ops:
        yield t[q], list(ops[q].values())


def crit(words):
    return [
        w
        for w in combinations(words, 4)
        if not (w[0] ^ w[1] ^ w[2] ^ w[3])
        and all((a ^ b).bit_count() == 2 for a, b in combinations(w, 2))
    ]


def rank(words):
    return fmpz_mat([bits(i) for i in words[:-1]]).rank()


def hot(words, orbits):
    ij = {a ^ b for o in orbits for a, b in o}
    return tuple(
        i
        for i in range(5)
        if (1 << i) in ij or (0 in ij and any(x ^ (1 << i) in words for x in words))
    )


def plus(op, i):
    return any(x ^ y == 1 << i and x > y for o in op for x, y in o)


def neg(op, i):
    return any(x ^ y == 1 << i and x < y for o in op for x, y in o)


def norule(words, op):
    ok = hot(words, op)
    sets = [
        set(range(5))
        if plus(op, i) == neg(op, i)
        else {j for j, w in enumerate(words) if bool(w & (1 << i)) == neg(op, i)}
        for i in ok
    ]
    return any((A & B and B & C and C & A) for A, B, C in combinations(sets, 3))
