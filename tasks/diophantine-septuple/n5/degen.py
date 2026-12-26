"""Non-degeneracy for all 20 triples and all six complementary pairs."""

from collections import Counter
from itertools import product
from math import prod

from input_row import A, choose, root, square
from quotients import H, curve, data


def main():
    poles, torsion, leading, known = set(), set(), set(), set()
    trials = Counter()
    for a in A:
        assert all(not square(1 - z / a) for z in A if z != a)
        poles.add(-1 / a)
    for T in choose(A, 3):
        others = [a for a in A if a not in T]
        s, h, k = data(T)
        roots = [-a * b for a, b in choose(T, 2)]
        for d in others:
            assert not square(d * prod(d - z for z in T))
            trials["anchor"] += 1
            X = k * d
            for r in roots:
                val = (r + prod(r - y for y in roots if y != r) / (X - r)) / k
                assert (X - r) * (k * val - r) == prod(r - y for y in roots if y != r)
                torsion.add(val)
        for i, j in choose(others, 2):
            X, Y = k * i, k * j
            for eps in (1, -1):
                slope = (root(curve(T, X)) + eps * root(curve(T, Y))) / (X - Y)
                D = slope * slope - h - X - Y
                assert D not in roots and not square(1 - D)
                assert (
                    (X - Y) ** 2 * D * D
                    - 2 * (X * Y * (X + Y + 2 * h) + k * s * (X + Y) + 2 * k * k) * D
                    + (X * Y - k * s) ** 2
                    - 4 * k * k * (X + Y + h)
                ) == 0
                known.add((T, i, j, D))
                a, b, c = (root(D - r) for r in roots)
                halves = {
                    D + u * a * b + v * a * c + u * v * b * c
                    for u, v in product((1, -1), repeat=2)
                }
                assert len(halves) == 4
                for n in halves:
                    f = curve(T, n)
                    assert n and f and square(f) and H(T, n) == 4 * D * f
                    assert k + next(z for z in others if z not in (i, j)) * n
                    leading.add(-k / n)
            trials["old pair"] += 1
    assert trials == {"anchor": 60, "old pair": 60}
    assert [len(X) for X in [poles, torsion, known, leading]] == [6, 180, 120, 480]
    assert all(v and not square(1 + v * a) for v in torsion | leading for a in A)
    print(
        "Non-degeneracy verified for 120 choices. All 180 torsion and 480 leading-coefficient candidates fail every old entry."
    )


if __name__ == "__main__":
    main()
