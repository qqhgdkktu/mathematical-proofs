"""Reproduce the obstruction using only exact rational arithmetic, Python 3.9+."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt, prod

if not __debug__:
    raise RuntimeError("Enable assertion checks")

T = tuple(
    map(Q, ("0", "-1428/5", "-35/4", "-4524/875", "-4929/3500", "-220/343", "-9/140"))
)


def square(x):
    return (
        x >= 0
        and isqrt(x.numerator * x.denominator) ** 2 == x.numerator * x.denominator
    )


def root(x):
    assert square(x)
    return Q(isqrt(x.numerator * x.denominator), x.denominator)


def cycles(U):
    for four in combinations(U, 4):
        for d in four[1:]:
            a = four[0]
            b, c = [x for x in four if x != d and x != a]
            yield a, d, b, c


def span(generators):
    return tuple(prod(y) for y in product(*[(1, x) for x in generators]))


def labels(cycle, U):
    a, d, b, c = cycle
    e, f = (b - a) / (b - d), (c - a) / (c - d)
    gamma = span((e, f, (1 - e) * (1 - f)))
    weights = (
        (b - a) * (c - a),
        (b - d) * (c - d),
        (a - b) * (d - b),
        (a - c) * (d - c),
    )
    assert square(prod(weights))
    assert all(any(square(g * w) for g in gamma) for w in weights)
    assert all(any(square(g * w) for w in span(weights)) for g in gamma)
    seen, ans = [], []
    for x in U:
        roots = [root(1 + t * x) for t in cycle]
        assert all(roots)

        def value(y):
            A, D, B, C = y
            return (A + B) * (D + B) * (D + C) * (A + C)

        h = value(roots)
        for mask in product([0, 1], repeat=4):
            if x == 0:
                continue
            changed = value([r * (-1) ** m for r, m in zip(roots, mask)])
            assert changed and square(
                changed * h * prod(w**m for w, m in zip(weights, mask))
            )
        for j, k in enumerate(seen):
            if any(square(k * g * h) for g in gamma):
                ans.append(j)
                break
        else:
            ans.append(len(seen))
            seen.append(h)
    return "".join(map(str, ans))


def rank(masks):
    basis = {}
    for value in masks:
        while value:
            lead = value.bit_length() - 1
            if lead not in basis:
                basis[lead] = value
                break
            value ^= basis[lead]
    return len(basis)


def stats(T):
    assert len(set(T)) == 7 and T[0] == 0
    assert all(1 + x * y > 0 and square(1 + x * y) for x, y in combinations(T, 2))
    E = list(combinations(T, 2))
    rows = [sum(1 << j for j, edge in enumerate(E) if t in edge) for t in T]
    assert rank(rows) == 6 and rank(rows + [(1 << 21) - 1]) == 7
    masks, zero, rest = [], Counter(), Counter()
    for a, d, b, c in cycles(T):
        H = sum(
            1 << i
            for i, (ell, r) in enumerate(E)
            if {ell, r} & {a, d} and {ell, r} & {b, c}
        )
        assert all(bin(H & row).count("1") % 2 == 0 for row in rows)
        masks.append(H)
        test = (a, d, b, c)
        if 0 in test:
            zero[labels(test, [Q(0)] + [v for v in T if v not in test])] += 1
        else:
            rest[labels(test, [v for v in T if v not in test])] += 1
    assert len(set(masks)) == 105 and rank(masks) == 14
    assert rank(masks[:60]) == 14
    triples = (
        (1, 2, 3),
        (1, 2, 4),
        (1, 2, 5),
        (1, 3, 6),
        (2, 4, 6),
        (3, 5, 6),
        (3, 4, 5),
    )
    covered = set()
    basis = []
    for subset in triples:
        edges = list(combinations(subset, 2))
        if covered:
            assert len(covered.intersection(edges)) == 1
        covered.update(edges)
        A = [T[0], *(T[i] for i in subset)]
        for a, d, b, c in list(cycles(A))[:2]:
            basis.append(
                sum(
                    1 << j
                    for j, (ell, r) in enumerate(E)
                    if {ell, r} & {a, d} and {ell, r} & {b, c}
                )
            )
    assert len(covered) == 15 and rank(basis) == 14
    assert rest == Counter({"012": 42, "011": 3})
    assert zero == Counter({"0123": 45, "0122": 7, "0112": 6, "0121": 2})
    print("S0395: 15 strict pair tests passed")
    print(
        "cycle masks: total, rank, rank using zero",
        len(masks),
        rank(masks),
        rank(masks[:60]),
    )
    print("cycles using 0", dict(zero))
    print("cycles omitting 0", dict(rest))


if __name__ == "__main__":
    stats(T)
