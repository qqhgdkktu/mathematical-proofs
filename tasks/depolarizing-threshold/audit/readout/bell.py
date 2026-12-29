"""Exact threshold of the Bell-basis Gram condition, readout.pdf §§13–14."""

from fractions import Fraction as Q
from itertools import permutations, product
from math import prod

from flint import fmpz_mpoly_ctx, fmpz_poly

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def determinant(a):
    indices = range(len(a))
    return sum(
        (-1) ** sum(p[i] > p[j] for i in indices for j in range(i + 1, len(a)))
        * prod(a[i][p[i]] for i in indices)
        for p in permutations(indices)
    )


def run():
    k, x = fmpz_mpoly_ctx.get(["k", "x"]).gens()
    y = k * k
    zero = 0 * k
    dim = range(5)

    def branch(p, i, j):
        s = i ^ j
        if s == 0:
            return int(i not in (0, p))
        if s == p:
            return 2 + int(i not in (0, p))
        return 4

    def columns(p):
        return [
            [
                k ** (int(i == p) + int(j == p)) if a == branch(p, i, j) else zero
                for a in dim
            ]
            for i, j in product(range(4), repeat=2)
        ]

    def dot(u, v):
        return sum(a * b for a, b in zip(u, v, strict=True))

    f = [k ** (int(i == 0) + int(j == 0)) for i, j in product(range(4), repeat=2)]
    m = [2 * y, 2, 2 * y, 2, 8 * k]
    d = [y * y + 1, 2, 2 * y, 2, 4 * (y + 1)]
    diag = [[d[i] if i == j else zero for j in dim] for i in dim]
    off = [
        [1, y, 0, 0, 0],
        [y, 1, 0, 0, 0],
        [0, 0, 0, 0, 2 * k],
        [0, 0, 0, 0, 2 * k],
        [0, 0, 2 * k, 2 * k, 2 * y + 2],
    ]
    for p, q in product(range(1, 4), repeat=2):
        v = list(zip(*columns(p), strict=True))
        w = list(zip(*columns(q), strict=True))
        assert [dot(f, b) for b in v] == m
        for i, j in product(dim, repeat=2):
            assert (
                dot(v[i], w[j]) + dot(v[j], w[i]) == 2 * (diag if p == q else off)[i][j]
            )
    print("PASS Bell shifts, mean and all 9 ordered pairs of nonzero characters")
    mat = [[diag[i][j] + x * off[i][j] for j in dim] for i in dim]
    assert determinant(mat) == 8 * y * (y + 1) * (x - 2) * (x + 1) ** 2 * (
        y**2 * x - 2 * y**2 - x - 2
    )
    diff = [
        [
            (y - 1) ** 4 * mat[i][j] - ((y + 3) ** 2 + x * (y - 1) ** 2) * m[i] * m[j]
            for j in dim
        ]
        for i in dim
    ]
    den = 8 * y * (y - 1) ** 16 * (x - 2) * (x + 1)
    det = determinant(diff)
    p = det // den
    assert den * p == det and p.degrees() == (14, 3)
    assert p.subs({"x": -1}) == 64 * y * (y + 1) * (11 * y * y + 2 * y + 3)
    assert p.subs({"x": 2}) == 128 * (y + 1) ** 2 * (y * y + 3)
    assert p(4, 0) == -268731802
    assert all(j % 2 == 0 for (j, _) in p.to_dict())
    assert sum(c * k**i for (i, j), c in p.to_dict().items() if j == 3) == -2 * (
        y - 1
    ) ** 5 * (y + 1)
    print("PASS determinant reduction and endpoints")
    print("p(k^2,x) =", p)
    disc = p.discriminant("x")
    dy = disc // (y - 1) ** 10
    assert disc == dy * (y - 1) ** 10 and dy.degrees() == (36, 0)
    assert all(i % 2 == j == 0 for i, j in dy.to_dict())
    D = fmpz_poly([dy.to_dict().get((2 * i, 0), 0) for i in range(19)])
    z = fmpz_poly([0, 1])
    shifted = D(z + 10)
    inside = sum(D[i] * (9 * z + 10) ** i * (1 + z) ** (18 - i) for i in range(19))
    assert all(inside[i] < 0 for i in range(19))
    assert shifted[0] < 0 and all(shifted[i] > 0 for i in range(1, 19))
    print("PASS D18 has no root in [9,10] and exactly one in (10,infinity)")
    print("D18(y) =", D)
    lo, hi = Q(321137868, 10**8), Q(321137869, 10**8)

    def fQ(a):
        return sum(int(D[i]) * a ** (2 * i) for i in range(19))

    assert fQ(lo) < 0 < fQ(hi)
    assert (
        Q(225344443, 10**9)
        < 3 / (hi * hi + 3)
        < 3 / (lo * lo + 3)
        < Q(225344446, 10**9)
        < Q(225345, 10**6)
    )
    print("PASS 3.21137868 < sqrt(y*) < 3.21137869, 0.225344443 < q_Bell < 0.225344446")


if __name__ == "__main__":
    run()
