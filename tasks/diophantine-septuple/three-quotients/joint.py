"""Finite consistency tests of the congruence-layer argument, modulo 32.

These examples do not assert that a Galois element equals a chosen lift.
The proof of Theorem 8 permits arbitrary lifts with the same leading term.
"""

from itertools import product
from random import Random
import arithmetic  # noqa: F401
from selmer import rank

IDENTITY = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))
J = ((0, 0, 1, 0), (0, 0, 0, 1), (-1, 0, 0, 0), (0, -1, 0, 0))
R = 32


def matrix(f):
    return tuple(tuple(f(i, j) % R for j in range(4)) for i in range(4))


def transpose(a):
    return matrix(lambda i, j: a[j][i])


def mul(a, b):
    return matrix(lambda i, j: sum(a[i][k] * b[k][j] for k in range(4)))


def minus(a):
    return matrix(lambda i, j: -a[i][j])


def inverse(a):
    return minus(mul(mul(J, transpose(a)), J))


def bracket(a, b):
    return mul(mul(a, b), mul(inverse(a), inverse(b)))


def lift(x, t):
    y = [sum(x[k] * J[k][j] for k in range(4)) for j in range(4)]
    return matrix(lambda i, j: IDENTITY[i][j] + t * x[i] * y[j])


def layer(a, n):
    assert mul(a, inverse(a)) == IDENTITY
    assert all(
        (a[i][j] - IDENTITY[i][j]) % n == 0 for i, j in product(range(4), repeat=2)
    )
    b = matrix(lambda i, j: (a[i][j] - IDENTITY[i][j]) // n)
    z = mul(b, minus(J))
    assert all((z[i][j] - z[j][i]) % 2 == 0 for i, j in product(range(4), repeat=2))
    return sum((z[i][j] % 2) << (4 * i + j) for i, j in product(range(4), repeat=2))


def trial(seed):
    # d, v1, v2, v3 have all off-diagonal pairings equal to one.
    d, v1, v2, v3 = (IDENTITY[0], IDENTITY[2], (1, 1, 1, 0), (1, 0, 1, 1))
    v = [v1, v2, v3]
    assert rank([sum(t << i for i, t in enumerate(x)) for x in [d, *v]]) == 4
    rng = Random(seed)

    def inertia(x):
        a = lift(x, 2)
        if seed:
            for _ in range(4):
                a = mul(a, lift([rng.randrange(8) for _ in range(4)], 4))
        return a

    g = [[inertia(x), inertia([a ^ b for a, b in zip(x, d)])] for x in v]
    h = [bracket(*pair) for pair in g]
    mid = [mul(x, x) for x in h] + [
        bracket(h[i], g[j][0]) for i, j in product(range(3), repeat=2) if i != j
    ]
    high = [mul(x, x) for x in mid] + [bracket(h[i], y) for i in range(3) for y in g[i]]
    assert [
        rank([layer(x, n) for x in elements])
        for n, elements in [(4, h), (8, mid), (16, high)]
    ] == [3, 6, 10]


if __name__ == "__main__":
    for i in range(64):
        trial(i)
    print("64 families of symplectic lifts modulo 32. Layer ranks 3, 6, 10.")
