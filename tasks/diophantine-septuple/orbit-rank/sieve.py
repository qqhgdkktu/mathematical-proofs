"""Finite projective sieve, with the same odd h used throughout each step."""

from math import lcm
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "quartic13"))
from orbit import projective, mul, point, P, S


def step(M, scale, primes):
    L = lcm(2, *(r for q, r in primes))
    assert M * scale % L == 0
    left = {(1 + M * v, h) for v in range(1, scale) for h in range(1, L, 2)}
    for q, r in primes:
        X, test = projective(q, r)
        left = {(m, h) for m, h in left if all(test(X[m % r][0], w) for w in X[h % r])}
        print(q, r, "survivors", len(left))
    assert not left
    print("m = 1 mod", M * scale)
    return M * scale


def main():
    X, test = projective(103, 4)
    assert mul(2, point(P, 103), 103) is not None
    assert point(S, 103) is not None
    for m in (1, 3):
        for h in (1, 3):
            assert [i for i in range(3) if all(test(X[m][i], w) for w in X[h])] == [0]
    M = step(4, 3, [(199, 3), (13, 6), (23, 12)])
    M = step(M, 2, [(1091, 24)])
    M = step(
        M,
        103,
        [
            (3797, 206),
            (8573, 206),
            (48079, 309),
            (74419, 412),
            (2467, 618),
            (18713, 618),
            (2543, 1236),
            (7487, 1236),
        ],
    )
    assert M == 2472


if __name__ == "__main__":
    main()
