"""Exact coefficient checks for readout.pdf §§5, 7–12 and 16."""

from fractions import Fraction as Q
from itertools import product

from flint import fmpz_mpoly_ctx

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def run():
    k, im = fmpz_mpoly_ctx.get(["k", "im"]).gens()
    one, zero = 1 + 0 * k, 0 * k
    nn, g = k * k + 3, k * k - 1
    dim, letters, basis = range(4), range(1, 4), range(2)
    I = [[one, zero], [zero, one]]
    P = [
        I,
        [[zero, one], [one, zero]],
        [[zero, -im], [im, zero]],
        [[one, zero], [zero, -one]],
    ]

    def delta(i, j):
        return int(i == j)

    def levi(i, j, r):
        return (i - j) * (j - r) * (r - i) // 2 if min(i, j, r) > 0 else 0

    def equal(x, y):
        assert (x - y) % (im**2 + 1) == 0, (x, y)

    def mul(i, j, a, b):
        return sum(P[i][a][h] * P[j][h][b] for h in basis)

    def entry(q, i, j, r):
        # q = 2 k (u,w,v). Environment row j, column r.
        u, w, v = q
        if not i:
            return 2 * k * delta(j, r)
        if not j:
            return u * delta(i, r)
        if not r:
            return w * delta(i, j)
        return -im * v * levi(j, r, i)

    def adj(q):
        return (q[1], q[0], q[2])

    def ev(B, a, b):
        f = [k, one, one, one]
        return sum(
            f[j] * f[r] * B[j][r] * mul(j, r, a, b) for j, r in product(dim, repeat=2)
        )

    def matrix(q, i):
        return [[entry(q, i, j, r) for r in dim] for j in dim]

    def pair(q, u, i, j):
        return [
            [sum(entry(adj(q), i, r, v) * entry(u, j, v, h) for v in dim) for h in dim]
            for r in dim
        ]

    clone = (k * (k - 1),) * 3
    mirror = (2 * k * k, 2 * one, -2 * k)
    # Each row contains (parameters, 4 b0, 8 k² b1).
    maps = [
        (clone, (k - 1) ** 2, (k - 1) ** 2 * k * (k + 3)),
        (mirror, 4 * one, -8 * k * k),
        (adj(mirror), 2 * (k * k + 1), 2 * (k * k + 1) * (k * k - 3)),
    ]
    for q, r0, r1 in maps:
        for i in dim:
            U = matrix(q, i)
            for a, b in product(basis, repeat=2):
                equal(ev(U, a, b), 2 * k * (nn if not i else g) * P[i][a][b])
        for r, v0, v1 in maps:
            for i, j in product(letters, repeat=2):
                W = pair(q, r, i, j)
                for a, b in product(basis, repeat=2):
                    xy = mul(i, j, a, b)
                    lhs = 3 * (nn * ev(W, a, b) - 4 * k * k * g * g * xy)
                    rhs = (
                        k * k * nn * r0 * v0 * (3 * delta(i, j) * I[a][b] - xy)
                        + r1 * v1 * xy
                    )
                    equal(lhs, rhs)
    print(
        "PASS exact Pauli isometry, 3 first-moment maps, all 81 centered mixed Gram blocks"
    )
    for i, j, a, b in product(letters, letters, basis, basis):
        xy = mul(i, j, a, b)
        diag = delta(i, j) * I[a][b]
        reverse = 3 * (g * nn * mul(j, i, a, b) + 4 * nn * diag - g * g * xy)
        equal(
            reverse,
            2 * nn * (k * k + 1) * (3 * diag - xy) - 4 * (k * k + 1) * (k * k - 3) * xy,
        )
    # identities in §§9–10 with denominators cleared
    equal(g * nn, 4 * k * k + (k * k + 1) * (k * k - 3))
    equal((k - 1) ** 2 * (2 * k * (k + 3) + nn), 3 * g * g)
    equal(3 * g * g - 16 * k * k - 4 * nn, (k * k - 9) * (3 * k * k + 1))
    equal(nn - (k - 1) ** 2, 2 * (k + 1))
    equal(
        (k * k + 1) * (k * k - 3) - 4 * k * k - k * (k - 1) ** 2 * (k + 3),
        -nn * (k + 1),
    )
    print("PASS reverse Gram, singleton, correction and sharp boundary identities")
    poly = lambda t: t**3 + 3 * t * t - t - 1
    lo = Q(675130870566646, 10**15)
    hi = lo + Q(1, 10**15)
    assert poly(lo) < 0 < poly(hi)
    assert (
        Q(2436518470, 10**10)
        < 3 * (1 - hi) / 4
        < 3 * (1 - lo) / 4
        < Q(2436518471, 10**10)
    )
    assert Q(100, 49) * (Q(81, 1000) + 3 * Q(81, 838)) > Q(3, 4)
    assert Q(33, 100) < (Q(3) + Q(1, 42)) ** -2 * Q(3, 4) + Q(1, 4)
    assert Q(1235, 10000) * Q(45, 100) * Q(33, 100) * Q(387, 100) / Q(118, 100) > Q(
        6, 100
    )
    assert 2 / (1 + Q(10541, 10000)) - 1 / (1 + Q(9128, 10000)) > Q(45, 100)
    assert Q(10541, 10000) ** 2 > Q(10, 9) and Q(9128, 10000) ** 2 < Q(5, 6)
    assert (13 - Q(21, 100)) ** 2 > 42
    print("PASS bracket of the one-site cubic and auxiliary rational bounds")


if __name__ == "__main__":
    run()
