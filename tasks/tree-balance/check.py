"""Finite checks for balance.py. Run with python3 -B check.py."""

from collections import Counter
from math import comb
from unittest import TestCase, main

from balance import (Scores, high_coefficients, high_count, joint,
                     low_coefficients, low_count, scores)


def expand(tree):
    """Split one leaf, keeping the children in a canonical tuple order."""
    if not tree:
        yield ((), ())
    else:
        for i in (0, 1):
            for enlarged in expand(tree[i]):
                yield tuple(sorted((enlarged, tree[1 - i])))


def leaves(tree):
    return sum(map(leaves, tree)) if tree else 1


def direct(tree):
    """Use individual depths and fresh counts, with labels in preorder."""
    edges = []
    s = c = 0

    def visit(t, v, depth):
        nonlocal s, c
        if not t:
            s += depth
            return
        c += abs(leaves(t[0]) - leaves(t[1]))
        for child in t:
            w = len(edges) + 2
            edges.append((v, w))
            visit(child, w, depth + 1)

    visit(tree, 1, 0)
    return edges, s, c


def all_splits(limit):
    """Maximize independently over all root sizes without binary digit sums."""
    best = [0, 0]
    counts = [0, 1]
    allowed = [set(), set()]
    for m in range(2, limit + 1):
        values = {a: best[a] + best[m-a] + a for a in range(1, m // 2 + 1)}
        best.append(max(values.values()))
        allowed.append({a for a in values if values[a] == best[m]})
        total = 0
        for a in allowed[m]:
            b = m - a
            if a == b:
                total += counts[a] + counts[a] * (counts[a] - 1) // 2
            else:
                total += counts[a] * counts[b]
        counts.append(total)
    return best, counts, allowed


class Check(TestCase):
    def test_graph(self):
        self.assertEqual(scores(4, []), Scores(1, 0, 0))
        self.assertEqual(scores(9, [(9, 4), (9, 3), (9, 2)]), Scores(3, 3, None))
        self.assertEqual(scores(1, [(1, 2), (1, 3), (2, 4), (2, 5), (2, 6)]),
                         Scores(4, 7, None))
        for bad in ([(1, 2)], [(1, 1)], [(1, 2), (2, 1)], [(1, 2), (1, 2)],
                    [(1, 2), (1, 3), (3, 2)], [(2, 3), (3, 2)], [(2, 3), (2, 4)],
                    [(1, -2)], [(1, 2.0)], [(1, False)], [(1, 2, 3)]):
            with self.assertRaises(ValueError):
                scores(1, bad)
        for f, args in [(high_count, (2, 4, 1)), (high_count, (2, 1, 0)),
                        (high_count, (3, 0, -1)), (joint, (0,)), (low_count, (1, -1))]:
            with self.assertRaises(ValueError):
                f(*args)
        n = 3000
        chain = [(i, n + i) for i in range(1, n)] + [(i, i + 1) for i in range(1, n)]
        self.assertEqual(scores(1, reversed(chain)),
                         Scores(n, n * (n + 1) // 2 - 1, comb(n - 1, 2)))

    def test_every_shape(self):
        # Wedderburn-Etherington numbers, OEIS A001190.
        totals = [1, 1, 1, 2, 3, 6, 11, 23, 46, 98, 207, 451, 983, 2179]
        shapes = {()}
        for n, total in enumerate(totals, 1):
            if n > 1:
                shapes = {child for tree in shapes for child in expand(tree)}
            self.assertEqual(len(shapes), total)
            histogram = Counter()
            for tree in shapes:
                edges, s, c = direct(tree)
                self.assertEqual(scores(1, reversed(edges)), Scores(n, s, c))
                histogram[s, c] += 1
            self.assertEqual(joint(n), histogram)

    def test_lower_edge(self):
        for n in range(1, 25):
            counts = Counter()
            for (s, c), multiplicity in joint(n).items():
                self.assertEqual((s - c) % 2, 0)
                k = (s - c) // 2 - n + 1
                self.assertGreaterEqual(k, 0)
                counts[k] += multiplicity
            for k in range(11):
                self.assertEqual(low_count(n, k), counts[k])
        for k in range(1, 21):
            p = low_coefficients(k)
            self.assertEqual(p[-1], 1)
            self.assertEqual(p[-2], 2 * (k - 1))
            self.assertEqual(low_count(2*k, k), 1 + sum((-1)**i * v for i, v in enumerate(p)))
        self.assertEqual(low_count(10**6, 3), 166664666673499994)

    def test_upper_edge(self):
        best, count, splits = all_splits(1032)
        digits = 0
        for n in range(1, len(best)):
            digits += (n - 1).bit_count()
            self.assertEqual(best[n], digits)
            if n <= 14:
                self.assertEqual(count[n], sum(c for (s, t), c in joint(n).items()
                                               if s - t == 2 * best[n]))
        self.assertEqual((count[10], count[12]), (6, 4))
        for m in range(1, 11):
            self.assertEqual(count[2**m], 1)
            h = 2**(m - 1)
            for d in range(1, min(h, len(best) - 2**m)):
                self.assertEqual(splits[2**m + d], {d, h} | {h+i for i in splits[d]})
            for d in range(1, h):
                self.assertEqual(splits[2**m - d], {h-d} | {h-d+i for i in splits[d]})
        for d in range(1, 9):
            for sign in (-1, 1):
                degree = 2*d - 1 if sign == 1 else d - 1
                self.assertGreater(high_coefficients(d, sign)[degree], 0)
                for m in range(d.bit_length(), 11):
                    self.assertEqual(high_count(m, d, sign), count[2**m + sign*d])
        # Recover the value at r from d later samples of a polynomial
        # of degree d-1. All samples use the independent all-splits table.
        for d in (3, 5, 6, 7):
            r = d.bit_length()
            earlier = sum((-1)**(j - 1) * comb(d, j) * count[2**(r+j) - d]
                          for j in range(1, d + 1))
            self.assertEqual(earlier, count[2**r - d])
            self.assertEqual(earlier, high_count(r, d, -1))
        m = 10**6
        self.assertEqual(high_count(m, 2, 1), m - 1 + comb(m + 1, 3))
        self.assertEqual(high_count(m, 4, -1), comb(m, 3))


if __name__ == "__main__":
    main(verbosity=2)
