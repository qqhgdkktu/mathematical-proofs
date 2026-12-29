"""Sackin and Colless scores and exact counts of unordered binary tree shapes."""

from argparse import ArgumentParser
from collections import Counter
from itertools import combinations_with_replacement, product
from json import loads
from math import comb
from typing import NamedTuple


class Scores(NamedTuple):
    leaves: int
    sackin: int
    colless: int | None


def _integer(value, minimum=1):
    if type(value) is not int or value < minimum:
        raise ValueError(f"expected an integer at least {minimum}")


def scores(root, edges):
    """Score directed parent-child pairs with positive integer vertex identifiers."""
    _integer(root)
    children = {root: []}
    seen = {root}
    for parent, child in edges:
        _integer(parent)
        _integer(child)
        if child in seen:
            raise ValueError("the root has no parent and each child appears once")
        seen.add(child)
        children.setdefault(parent, []).append(child)
        children.setdefault(child, [])

    # Every child has at most one parent, so the root cannot reach a cycle.
    order = [root]
    for v in order:
        order.extend(children[v])
    if len(order) != len(children):
        raise ValueError("all vertices must be reachable from the root")

    size = {}
    sackin = colless = 0
    for v in reversed(order):
        parts = [size[w] for w in children[v]]
        if not parts:
            size[v] = 1
            continue
        if len(parts) == 1:
            raise ValueError("unary vertices are excluded")
        size[v] = sum(parts)
        sackin += size[v]
        if len(parts) > 2:
            colless = None
        elif colless is not None:
            colless += abs(parts[0] - parts[1])
    return Scores(size[root], sackin, colless)


def _pairs(table, a, b):
    """Yield the two score keys and the number of unordered pairs of shapes."""
    left, right = table[a], table[b]
    pairs = combinations_with_replacement(left, 2) if a == b else product(left, right)
    for u, v in pairs:
        if a == b and u == v:
            yield u, v, comb(left[u] + 1, 2)
        else:
            yield u, v, left[u] * right[v]


def joint(n):
    """Return frequencies by (Sackin, Colless) on unlabelled binary shapes."""
    _integer(n)
    table = [None, Counter({(0, 0): 1})]
    for m in range(2, n + 1):
        row = Counter()
        for a in range(1, m // 2 + 1):
            b = m - a
            for (s, c), (t, h), count in _pairs(table, a, b):
                row[s + t + m, c + h + b - a] += count
        table.append(row)
    return table[n]


def _differences(values):
    """Coefficients in the binomial basis starting at the first sample."""
    result = []
    while values:
        result.append(values[0])
        values = [b - a for a, b in zip(values, values[1:])]
    return tuple(result)


def _evaluate(coefficients, offset):
    return sum(c * comb(offset, i) for i, c in enumerate(coefficients))


def _low(k, n):
    # Truncate all intermediate rows at excess k. Every root toll is nonnegative.
    table = [None, Counter({0: 1})]
    for m in range(2, n + 1):
        row = Counter()
        for a in range(1, min(m // 2, k + 1) + 1):
            for i, j, count in _pairs(table, a, m - a):
                excess = i + j + a - 1
                if excess <= k:
                    row[excess] += count
        table.append(row)
    return [row[k] for row in table[1:]]


def low_coefficients(k):
    """Binomial coefficients for excess k in the variable n - (2k+1)."""
    _integer(k, 0)
    return _differences(_low(k, 3 * k + 1)[2 * k:])


def low_count(n, k):
    """Count binary shapes with Sackin minus Colless equal to 2(n-1+k)."""
    _integer(n)
    _integer(k, 0)
    if n <= 2 * k:
        return _low(k, n)[-1]
    return _evaluate(low_coefficients(k), n - 2 * k - 1)


def _splits(n):
    # B(t) is the binary digit sum over [0,t), including B(0) = 0.
    digits = [0]
    for i in range(n):
        digits.append(digits[-1] + i.bit_count())
    return [tuple(a for a in range(1, m // 2 + 1)
                  if digits[m] == digits[a] + digits[m - a] + a)
            for m in range(n + 1)]


def _combine(row, m, splits):
    return sum(row[a] * row[m - a] if 2 * a != m else comb(row[a] + 1, 2)
               for a in splits[m])


def high_coefficients(d, sign):
    """Binomial coefficients for the maximum-score count at 2**m + sign*d."""
    _integer(d)
    if type(sign) is not int or sign not in (-1, 1):
        raise ValueError("sign must be -1 or +1")
    power = 1 << d.bit_length()
    limit = power + d if sign == 1 else power
    splits = _splits(limit)

    # Count maximizers directly only up to the initial dyadic window.
    base = [0, 1]
    for m in range(2, limit + 1):
        base.append(_combine(base, m, splits))
    row = [base[power + sign * i] for i in range(d + 1)]
    samples = [row[d]]
    degree = 2 * d - 1 if sign == 1 else d - 1
    for _ in range(degree):
        row = [1] + [row[i] + _combine(row, i, splits)
                     + (base[i] if sign == 1 else 0)
                     for i in range(1, d + 1)]
        samples.append(row[d])
    return _differences(samples)


def high_count(m, d, sign):
    """Count shapes maximizing Sackin minus Colless on 2**m + sign*d leaves."""
    _integer(d)
    _integer(m, d.bit_length())
    return _evaluate(high_coefficients(d, sign), m - d.bit_length())


def main():
    parser = ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="mode", required=True)
    score = modes.add_parser("score", help="root and JSON array of directed edges")
    score.add_argument("root", type=int)
    score.add_argument("edges", type=loads)
    histogram = modes.add_parser("joint", help="joint histogram of binary shapes")
    histogram.add_argument("n", type=int)
    low = modes.add_parser("low", help="count shapes with S-C = 2(n-1+k)")
    low.add_argument("n", type=int)
    low.add_argument("k", type=int)
    high = modes.add_parser("high", help="count maximizers at 2**m + offset leaves")
    high.add_argument("m", type=int)
    high.add_argument("offset", type=int, help="nonzero signed offset")
    args = parser.parse_args()
    try:
        if args.mode == "score":
            if not isinstance(args.edges, list) or not all(isinstance(e, list) for e in args.edges):
                parser.error("edges must be a JSON array of pairs")
            print(scores(args.root, args.edges))
        elif args.mode == "joint":
            print("Sackin Colless shapes")
            for (s, c), count in sorted(joint(args.n).items()):
                print(s, c, count)
        elif args.mode == "low":
            print(low_count(args.n, args.k))
        else:
            print(high_count(args.m, abs(args.offset), 1 if args.offset > 0 else -1))
    except (ValueError, TypeError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
