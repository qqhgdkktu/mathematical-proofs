"""Comparison on the 116 original square-norm sublists in pre23.txt."""

from ast import literal_eval
from pathlib import Path
from itertools import combinations
from math import gcd

from covers import labels, stage
from support import pairs, ORIGIN
from triangles import triangle


def obstruction(T):
    for A in combinations([1] + [x for x, s in T], 3):
        if {x * y // gcd(x, y) ** 2 for x, y in combinations(A, 2)} == {
            119,
            1330,
            3230,
        }:
            return True
    return False


def run():
    L = [
        literal_eval(s)
        for s in Path(__file__).with_name("pre23.txt").read_text().splitlines()
    ]
    assert len(set(L)) == len(L) == 116
    assert all(ORIGIN not in t and len(t) == len(set(x for x, s in t)) for t in L)
    assert sum(obstruction(t) for t in L) == 29
    for t in L:
        assert obstruction(t) == any(
            triangle(1, A) for A in combinations([1] + [x for x, s in t], 3)
        )
    assert sum({119, 1330} <= {x for x, s in t} for t in L) == 16
    print(
        "base obstruction hits 29/116 sublists, including 16/116 at the original origin"
    )
    L = [t for t in L if all(labels(*e) for e in pairs(t))]
    print("nonempty descents", len(L))
    assert len(L) == 114
    U = L
    for i, p in enumerate((3, 7, 11, 19)):
        U = [t for t in U if stage(t, [p])]
        L = [t for t in L if stage(t, (3, 7, 11, 19)[: i + 1])]
        assert len(L) == [114, 13, 5, 0][i]
        print("prime", p, "separate", len(U), "joint", len(L))
    assert len(U) == 20


if __name__ == "__main__":
    run()
