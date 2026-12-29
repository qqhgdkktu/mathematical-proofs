"""Regression controls against global examples, with no imported tilings."""

import json
import sys
from fractions import Fraction
from itertools import combinations, product
from math import gcd
from pathlib import Path

from check import classify
from packing import verify


def cheap_cuts(q, cubes, axis):
    # The set of active cubes is constant between consecutive face levels.
    planes = set()
    for t in {cube[axis] for cube in cubes}:
        plane = frozenset(i for i, c in enumerate(cubes) if c[axis] <= t < c[axis] + c[3])
        if sum(Fraction(q, cubes[i][3]) for i in plane) <= 47:
            planes.add(plane)
    return planes


def examples(path, bounds, witnesses):
    seen = set()
    total = 0
    for label, (q, cubes) in json.loads(path.read_text()).items():
        assert len(cubes) == int(label)
        assert all(s > 0 and min(x, y, z) >= 0 and max(x, y, z) + s <= q
                   for x, y, z, s in cubes)
        assert sum(c[3] ** 3 for c in cubes) == q ** 3
        for a, b in combinations(cubes, 2):
            assert any(a[i] + a[3] <= b[i] or b[i] + b[3] <= a[i] for i in range(3))
        for planes in product(*(cheap_cuts(q, cubes, a) for a in range(3))):
            union = frozenset().union(*planes)
            if len(union) == len(cubes):
                continue
            sides = [cubes[i][3] for i in union]
            g = gcd(q, *sides)
            key = q // g, tuple(sorted(s // g for s in sides))
            assert key in witnesses
            for axis in range(3):
                other = planes[(axis + 1) % 3] | planes[(axis + 2) % 3]
                for t in range(q):
                    area = sum(cubes[i][3] ** 2 for i in other
                               if cubes[i][axis] <= t < cubes[i][axis] + cubes[i][3])
                    assert area >= bounds[key] * g * g
            seen.add(key)
            total += 1
    print(f"{total} cheap triples with positive volume left over, {len(seen)} stocks")
    assert (total, len(seen)) == (230, 14)


def corruptions(witnesses):
    # Seven octants cover three planes through the corner opposite the gap.
    key = 2, (1,) * 7
    cuts, cubes = witnesses[key]
    verify(*key, cuts, cubes)
    for wrong, boxes in (
        (cuts, cubes[1:]),
        (cuts, cubes[1:] + (cubes[1],)),
        (cuts, cubes[1:] + ((-1, 0, 0, 1),)),
        (tuple(1 - t for t in cuts), cubes),
    ):
        try:
            verify(*key, wrong, boxes)
        except AssertionError:
            continue
        raise AssertionError("accepted a corrupted certificate")
    print("Rejected omission, duplication, escape and misplaced cuts")


if __name__ == "__main__":
    _, bounds, witnesses = classify()
    corruptions(witnesses)
    if len(sys.argv) == 2:
        examples(Path(sys.argv[1]), bounds, witnesses)
