"""Polynomial identities in Gaussian integers and rational checks."""

from fractions import Fraction as Q
from itertools import permutations, product
from math import comb, prod

from flint import fmpz_mpoly_ctx


def pauli():
    k, i, u, w, v, uc, wc, vc = fmpz_mpoly_ctx.get("k i u w v uc wc vc".split()).gens()
    x = (u, w, v)
    I = [[1, 0], [0, 1]]
    P = [I, [[0, 1], [1, 0]], [[0, -i], [i, 0]], [[1, 0], [0, -1]]]
    dim = range(4)
    axes = range(1, 4)
    S = range(2)
    nn = k * k + 3
    scale = (k, 1, 1, 1)

    def levi(a, b, c):
        return (a - b) * (b - c) * (c - a) // 2 if min(a, b, c) > 0 else 0

    def entry(vals, axis, j, h):
        a, b, c = vals
        if not axis:
            return int(j == h)
        if not j:
            return a * int(axis == h)
        if not h:
            return b * int(axis == j)
        return -i * c * levi(j, h, axis)

    def equal(a, b):
        assert (a - b + 0 * k) % (i**2 + 1) == 0, (a, b)

    def mul(a, b, j, h):
        return sum(P[a][j][r] * P[b][r][h] for r in S)

    # Check columns, first moments, all mixed moments with independent
    # complex parameters for the original and the conjugate map.
    z = k * (u + w) + 2 * v
    zc = k * (uc + wc) + 2 * vc
    A = uc * u + k * k * wc * w + 2 * vc * v
    B = uc * u + vc * v + k * (wc * v + vc * w)
    for a, h, j, l in product(axes, dim, S, S):
        col = sum(entry(x, a, h, r) * scale[r] * P[r][j][l] for r in dim)
        equal(col, (u if h == 0 else k * w if h == a else v) * mul(h, a, j, l))
    for a, b, j, l in product(dim, dim, S, S):
        out = sum(
            scale[r]
            * scale[s]
            * mul(r, s, j, l)
            * sum(entry((wc, uc, vc), a, r, h) * entry(x, b, h, s) for h in dim)
            for r, s in product(dim, repeat=2)
        )
        factor = (
            (nn if b == 0 else z)
            if a == 0
            else (zc if b == 0 else (A if a == b else B))
        )
        equal(out, factor * mul(a, b, j, l))
    print("PASS 48 column and 64 Pauli Gram entries over Gaussian polynomials")
    # e=(1,1,1) gives a representation at the cloning point.
    for a, b, r, s in product(axes, axes, dim, dim):
        out = sum(entry((1, 1, 1), a, r, j) * entry((1, 1, 1), b, j, s) for j in dim)
        equal(
            out,
            int(a == b and r == s)
            + i * sum(levi(a, b, j) * entry((1, 1, 1), j, r, s) for j in axes),
        )
    for j, l, a, b in product(S, repeat=4):
        equal(
            -I[j][a] * I[l][b] + sum(P[h][j][a] * P[h][b][l] for h in axes),
            2 * (int(j == l and a == b) - I[j][a] * I[l][b]),
        )
    # d, the tangent in (8) and the equality defining t_*.
    dd = 2 * (3 * k * k + 1)
    assert dd * (nn + k * k - 1) == (nn * (nn + k * k - 1) - 2 * (k * k - 1) ** 2) * (
        k * k + 1
    )
    assert 4 * k * k * (1 + k * k) + 2 * (k * k + 1) ** 2 == dd * (k * k + 1)
    assert 2 * k * (u + k * k * w) + 2 * (k * k + 1) * v == (k * k + 1) * z - k * (
        k * k - 1
    ) * (u - w)
    # (9), with common denominator (k-1) N^2 and mu=lambda+s*k.
    s = 2 * (k + 1)
    la = 4 * (k + 1) ** 2
    mu = la + s * k * (k - 1)
    assert s * mu == la * nn + s * s * (k - 1)
    hh = (k - 1) * (la + s * (k + 2) * (k - 1))
    Ae = u + k * k * w + 2 * v
    Be = u + v + k * (w + v)
    assert la * Ae + 2 * s * (k - 1) * Be - s * (k - 1) * z == mu * z - hh * (u - w)
    print(
        "PASS Pauli representation, Bell reflection, normalized vectors, tangents (8) and (9)"
    )
    chars = []
    for perm in permutations(range(3)):
        inv = sum(perm[j] > perm[l] for j in range(3) for l in range(j + 1, 3))
        for signs in product((-1, 1), repeat=3):
            if prod(signs) * (-1) ** inv == 1:
                chars.append(sum(signs[j] for j in range(3) if perm[j] == j))
    assert len(chars) == 24
    assert [sum(c**r for c in chars) for r in range(4)] == [24, 0, 24, 24]
    assert sum((1 + c) ** 3 for c in chars) == 5 * 24
    print("PASS Clifford invariants of ranks 0 to 3, local dimension 5")


def constants():
    f = lambda t: t**3 + 3 * t**2 - t - 1
    t = Q(67513087057, 10**11)
    assert f(t) > 0 > f(t - Q(1, 10**11))
    assert (1 + 3 * t) / (1 - t) < Q(31, 10) ** 2
    k = Q(31, 10)
    assert 2 * (k + 1) / (k * k + 3) >= Q(65, 100)
    assert 4 * (k + 1) ** 2 / ((k - 1) * (k * k + 3)) >= Q(253, 100)
    assert Q(253, 100) - 2 > Q(4, 9)
    assert Q(168, 100) ** 2 < Q(283, 100) and Q(136, 100) ** 2 < Q(186, 100)
    assert 4 / (1 + Q(5, 36)) - 1 == Q(103, 41) < Q(253, 100)
    assert (1 - t) / (1 + t) > Q(193, 1000)
    assert t * t / (1 - t * t) < Q(21, 25)
    assert Q(621, 1000) ** 2 < Q(386, 1000)
    assert Q(1, 5) + Q(186, 1000) ** 2 / Q(18, 10) < Q(22, 100)
    assert (2 * Q(21, 25)) ** 2 * Q(22, 100) < Q(4, 5) ** 2
    bounds = []
    for m, row in [(2, [2, 4, 2]), (3, [0, 4, 4, 0])]:
        assert sum(comb(m, j) * v for j, v in enumerate(row)) == 3 * 2**m
        for j in range(m + 1):
            c = Q(21, 25) ** m * Q(25, 19) ** j
            c *= sum(
                comb(m - j, l) * Q(1, 4) ** l * Q(row[l], 3) ** 2
                for l in range(m - j + 1)
            )
            assert c < 1
            bounds.append(c)
    assert bounds == [
        Q(2401, 2500),
        Q(392, 475),
        Q(196, 361),
        Q(3087, 3125),
        Q(9261, 11875),
        Q(4116, 9025),
        Q(0),
    ]
    print(
        "PASS threshold bracket, constants, seven pair and triple bounds, trial bound < 0.8"
    )


def four():
    a, b, c, h, d, y, s = fmpz_mpoly_ctx.get("a b c h d y s".split()).gens()
    pi = {0: 15, 15: 0}
    for l in range(4):
        left, right = 1 << l, 15 ^ (1 << ((l + 1) % 4))
        pi[left] = right
        pi[right] = left
    for i in range(16):
        pi.setdefault(i, i)
    assert all(pi[pi[j]] == j for j in range(16))
    assert sum(pi[i] == i for i in pi) == 6
    value = sum(
        prod(((c, a), (b, h))[(i >> j) & 1][(pi[i] >> j) & 1] for j in range(4))
        for i in pi
    )
    P = a**4 + b**4 + 4 * d * (a * a + b * b) + 6 * d**2
    assert value == a**4 + b**4 + 4 * c * h * (a * a + b * b) + 6 * (c * h) ** 2
    assert (
        P
        == (a + b) ** 4
        + 4 * ((a + b) ** 2 + a * b) * (d - a * b)
        + 6 * (d - a * b) ** 2
    )
    assert 12 * 12 > 2 * 64
    print(
        "PASS all 16 orbit entries of the four-site test, tangent polynomial and Hessian bound"
    )


if __name__ == "__main__":
    pauli()
    constants()
    four()
