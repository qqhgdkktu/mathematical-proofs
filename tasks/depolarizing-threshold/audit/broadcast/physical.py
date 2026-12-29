"""Direct physical marginal tests, independently of SymPy's coupling coefficients.

Build each intertwiner by solving the raising and Casimir constraints.
All computations in this file are numerical. Test every input matrix unit.
"""

from functools import reduce
from itertools import permutations
from math import comb, sqrt

import numpy as np


def kron(*args):
    return reduce(np.kron, args)


def sym(n):
    m = np.zeros((2**n, n + 1))
    for j in range(2**n):
        h = j.bit_count()
        m[j, h] = 1 / sqrt(comb(n, h))
    return m


def ladder(d):
    return np.diag([sqrt((k + 1) * (d - k - 1)) for k in range(d - 1)], -1)


def isom(dimensions, j, total):
    a, b, e = dimensions
    z = [np.diag(np.arange(d)[::-1] - (d - 1) / 2) for d in dimensions]

    def local(p, i):
        return kron(*(p if j == i else np.eye(d) for j, d in enumerate(dimensions)))

    z12 = local(z[0], 0) + local(z[1], 1)
    zall = z12 + local(z[2], 2)
    d12 = local(ladder(a), 0) + local(ladder(b), 1)
    down = d12 + local(ladder(e), 2)
    cas = z12 @ z12 + z12 + d12 @ d12.T
    eq = np.vstack((cas - j * (j + 1) * np.eye(a * b * e), down.T))
    ids = np.flatnonzero(zall.diagonal() == total)
    _, values, basis = np.linalg.svd(eq[:, ids], full_matrices=False)
    assert sum(values < 1e-10) == 1
    v = np.zeros(a * b * e)
    v[ids] = basis[-1]
    cols = [v]
    for k in range(int(2 * total)):
        cols.append(down @ cols[-1] / sqrt((k + 1) * (2 * total - k)))
    w = np.array(cols).T
    assert np.linalg.norm(w.T @ w - np.eye(w.shape[1])) < 1e-12
    return w.reshape(a, b, e, -1)


def marginal(v, w, x, i):
    if i == 0:
        return np.einsum("abci,ij,dbcj->ad", v, x, w, optimize=True)
    return np.einsum("abci,ij,adcj->bd", v, x, w, optimize=True)


def mixture(vs, mat, x, i):
    assert np.linalg.eigvalsh(mat).min() > -1e-13
    return sum(
        mat[r, s] * marginal(v, w, x, i)
        for r, v in enumerate(vs)
        for s, w in enumerate(vs)
    )


def dep(x, t):
    return t * x + (1 - t) * np.trace(x) * np.eye(2) / 2


def physical(x, t, n):
    # Direct action on tensor products of physical one-qubit matrix units.
    out = np.zeros_like(x)
    for i, j in zip(*np.nonzero(x), strict=True):
        out += x[i, j] * kron(
            *(
                dep(np.outer(np.eye(2)[(i >> k) & 1], np.eye(2)[(j >> k) & 1]), t)
                for k in reversed(range(n))
            )
        )
    return out


def units(d):
    for i in np.eye(d):
        for j in np.eye(d):
            yield np.outer(i, j)


trip = sym(2)
hi = sym(3)
six = sym(6)
sing = np.array([0, 1, -1, 0]) / sqrt(2)
singlet = np.outer(sing, sing)


def upper(x):
    return hi @ x @ hi.T


def lower(x):
    y = kron(singlet, x).reshape((2,) * 6)
    return (
        sum(
            y.transpose(p + tuple(j + 3 for j in p)).reshape(8, 8)
            for p in permutations(range(3))
        )
        / 6
    )


def align(v, w, outcome, sgn):
    return w * np.sign(
        sgn
        * marginal(v, w, np.diag([1] + [0] * (v.shape[-1] - 1)), 0)[outcome, outcome]
    )


def errors():
    t = 0.675907171257034884
    h = (1 - t * t) / 4
    w = 4 * (t - h) / (3 * (1 - 2 * h))
    i2 = isom((3, 3, 3), 2, 1)
    i0 = align(i2, isom((3, 3, 3), 0, 1), 1, -1)
    v = sqrt(w) * i2 + sqrt(1 - w) * i0
    for x in units(3):
        pure = trip @ x @ trip.T
        for i in range(2):
            copy = (
                h * (pure + np.trace(x) * singlet)
                + (1 - 2 * h) * trip @ marginal(v, v, x, i) @ trip.T
            )
            yield np.linalg.norm(copy - physical(pure, t, 2))
    t = 169 / 250
    h = (1 - t * t) / 2
    b = (1 - t) / 2
    u = 19 / 20
    c = 2 * sqrt(5 / 3) * (3 * (1 - u) / 4 + u / 20 - b)
    m = np.array([[1 - u, c], [c, u]])
    v1 = isom((4, 2, 2), 1, 1.5)
    v2 = align(v1, isom((4, 2, 2), 2, 1.5), 0, -1)
    w3 = isom((4, 4, 4), 3, 1.5)
    w1 = align(w3, isom((4, 4, 4), 1, 1.5), 0, 1)
    w2 = isom((4, 4, 4), 2, 1.5)
    e = 57618319 * sqrt(21) / 2998905000
    M = np.array(
        [
            [34393897 / 35701250, e, 0],
            [e, 856191 / 71402500, 0],
            [0, 0, 351703 / 14280500],
        ]
    )
    for x in units(4):
        mixed = h * (
            upper(mixture([v1, v2], m, x, 0)) + lower(mixture([v1, v2], m, x, 1))
        )
        for i in range(2):
            copy = mixed + t * t * upper(mixture([w3, w1, w2], M, x, i))
            yield np.linalg.norm(copy - physical(upper(x), t, 3))
    for x in units(2):
        proj = six @ six.T
        full = (2 / 7) * proj @ kron(dep(x, 5 * t / 4), np.eye(32)) @ proj
        coeff = t * (1 + 5 * t * t) / (3 * (1 + t * t))
        clone = (
            (2 / 3)
            * (trip @ trip.T)
            @ kron(dep(x, 1.5 * coeff), np.eye(2))
            @ (trip @ trip.T)
        )
        for i in range(2):
            high = np.trace(full.reshape(8, 8, 8, 8), axis1=i, axis2=i + 2)
            low = np.trace(clone.reshape(2, 2, 2, 2), axis1=i, axis2=i + 2)
            yield np.linalg.norm(
                h * high + (1 - h) * lower(low) - physical(lower(x), t, 3)
            )


if __name__ == "__main__":
    residuals = list(errors())
    assert len(residuals) == 58
    assert np.all(np.isfinite(residuals)) and max(residuals) < 1e-12, max(residuals)
    print("PASS 58 physical output matrix-unit comparisons to tolerance 1e-12")
