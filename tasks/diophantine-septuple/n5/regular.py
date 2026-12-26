"""Finite test of every regular subset through a new entry."""

from collections import Counter
from fractions import Fraction as Q
from math import prod

from input_row import A, choose, root, square


def R(T):
    U = tuple(T) + (Q(0),) * (6 - len(T))
    _, a, b, _c, d, e, f = [sum(prod(W) for W in choose(U, j)) for j in range(7)]
    value = (a - e) ** 2 - 4 * (1 + f) * (1 + f + b + d)
    x, y, z = U[:3]
    r, s, t = U[3:]
    bracket = (
        x
        + y
        + z
        + 2 * x * y * z
        - r
        - s
        - t
        - 2 * r * s * t
        + x * y * z * (r * s + s * t + r * t)
        - r * s * t * (x * y + y * z + x * z)
    )
    assert value == bracket**2 - 4 * prod(
        1 + v * w for T in (U[:3], U[3:]) for v, w in choose(T, 2)
    )
    return value


def roots(T):
    c = R(T)
    aa = R((*T, Q(1)))
    bb = R((*T, Q(-1)))
    a = (aa + bb) / 2 - c
    b = (aa - bb) / 2
    assert 4 * a + 2 * b + c == R((*T, Q(2)))
    if not a:
        assert b or c
        return {-c / b} if b else set()
    D = b * b - 4 * a * c
    return {(-b + sign * root(D)) / (2 * a) for sign in (-1, 1)} if square(D) else set()


def checks():
    assert len(set(A)) == 6 and 0 not in A
    assert all(square(1 + x * y) for x, y in choose(A, 2))
    B = Q(-171988, 263835)
    assert [i + 1 for i, x in enumerate(A) if not square(1 + B * x)] == [6]
    assert not any(square(1 + x * x) for x in A)
    old = [R(T) for j in range(3, 7) for T in choose(A, j)]
    assert len(old) == 42 and all(old)
    test = set()
    for j in range(2, 6):
        S = {z for T in choose(A, j) for z in roots(T) if z and z not in A}
        assert len(S) == {2: 30, 3: 40, 4: 30, 5: 12}[j]
        print(j + 1, len(S))
        test |= S
    bad = Counter(sum(not square(1 + z * x) for x in A) for z in test)
    assert bad == {1: 1, 2: 29, 3: 39, 4: 30, 6: 12}
    print(len(test), sorted(bad.items()))
    return test


if __name__ == "__main__":
    checks()
