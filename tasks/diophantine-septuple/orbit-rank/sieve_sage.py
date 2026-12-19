"""Independent finite-field sieve for the candidate index."""

from math import lcm
from sage.all import GF, EllipticCurve

if not __debug__:
    raise RuntimeError("Enable assertion checks.")

rows = [
    (3, [(199, 3), (13, 6), (23, 12)]),
    (2, [(1091, 24)]),
    (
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
    ),
]


def points(q, r):
    F = GF(q)
    E = EllipticCurve(F, [0, 601, 0, -4469256, 2857971600])
    P = E(0, 53460)
    S = E(1296, 15876)
    assert P.order() == r and S.order() == 3 and F(1485)

    def x(T):
        return (int(T[0]), int(T[2]))

    values = [[x(n * P + j * S) for j in range(3)] for n in range(r)]
    assert values[0][0] == (0, 0)  # projective O = (0:1:0)
    values = [[(1, 0) if not b else (a, b) for a, b in row] for row in values]
    squares = {x * x % q for x in range(q)}

    def compatible(P, Q):
        return (P[0] * Q[0] + 1485**2 * P[1] * Q[1]) % q in squares

    return values, compatible


T, ok = points(103, 4)
assert all(
    [j for j in range(3) if all(ok(T[m][j], x) for x in T[h])] == [0]
    for m in (1, 3)
    for h in (1, 3)
)
M = 4
for d, tests in rows:
    L = lcm(2, *(r for q, r in tests))
    keep = {(u, h) for u in range(1, d) for h in range(1, L, 2)}
    for q, r in tests:
        assert M * d % r == 0
        T, ok = points(q, r)
        keep = {
            (u, h)
            for u, h in keep
            if all(ok(T[(1 + M * u) % r][0], x) for x in T[h % r])
        }
        print(q, r, len(keep), flush=True)
    assert not keep
    M *= d
assert M == 2472
print("m = 1 (mod 2472)")
