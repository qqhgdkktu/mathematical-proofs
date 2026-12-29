"""Independent finite-dimensional diagnostics for §§7–12 of the broadcast paper.

Run python -B asymmetry_check.py.
Requires numpy. Group-combinatorics checks are exact. Entropy, norm and
fidelity diagnostics use floating point and are not an all-length proof.
"""

from fractions import Fraction
from itertools import permutations, product
from math import log, sqrt

import numpy as np

I, X, Y, Z = (
    np.array(m, dtype=complex)
    for m in (
        [[1, 0], [0, 1]],
        [[0, 1], [1, 0]],
        [[0, -1j], [1j, 0]],
        [[1, 0], [0, -1]],
    )
)
bell = np.array([1, 0, 0, 1], dtype=complex) / sqrt(2)
P = np.outer(bell, bell)
TOL = 1e-9
rand = np.random.default_rng(20261229)


def invpair(a, b):
    return tuple(a[b[i]] for i in range(len(a)))


def swap(n, i, j):
    p = list(range(n))
    p[i], p[j] = p[j], p[i]
    return tuple(p)


def check_combinatorics():
    for m in range(2, 8):
        S = set(permutations(range(m)))
        involutions = {p for p in S if invpair(p, p) == tuple(range(m))}
        assert {invpair(a, b) for a, b in product(involutions, repeat=2)} == S
        H = {tuple(range(m))}
        for j in range(1, m):
            new = [invpair(swap(m, i, j), p) for i in range(j + 1) for p in H]
            assert len(new) == len(set(new))
            H = set(new)
        assert S == H
    assert (2 * Fraction(1, 2)) ** 2 + (2 * Fraction(2, 3)) ** 2 == Fraction(25, 9)
    assert Fraction(1, 2) < Fraction(25, 27)
    assert Fraction(1, 16) / (2 * Fraction(25, 27)) == Fraction(27, 800)


def randU(n):
    return np.linalg.qr(rand.normal(size=(n, n)) + 1j * rand.normal(size=(n, n)))[0]


def trprod(A, B):
    return np.trace(A @ B).real


def logm(A):
    e, U = np.linalg.eigh(A)
    assert e[0] > 0
    return (U * np.log(e)) @ U.conj().T


def rel(A, B):
    return trprod(A, logm(A) - logm(B))


def n1(A):
    return np.sum(np.abs(np.linalg.eigvalsh(A)))


def op(A):
    return np.max(np.abs(np.linalg.eigvalsh(A)))


def perm(A, p, ref):
    m = len(p) + int(ref)
    axes = ([0] + [1 + i for i in p]) if ref else list(p)
    return (
        A.reshape([2] * (2 * m))
        .transpose(axes + [i + m for i in axes])
        .reshape(A.shape)
    )


def noise(A, n, t, ref=False):
    for i in range(n):
        terms = []
        for j, U in enumerate((I, X, Y, Z)):
            Ufull = np.kron(
                np.kron(np.eye(2 ** (i + int(ref))), U), np.eye(2 ** (n - i - 1))
            )
            terms.append(
                ((1 + 3 * t if j == 0 else 1 - t) / 4) * (Ufull @ A @ Ufull.conj().T)
            )
        A = sum(terms)
    return A


def average(A, perms, ref=True):
    return sum(perm(A, p, ref) for p in perms) / len(perms)


def marginal(A):
    e = len(A) // 2
    return A[:e, :e] + A[e:, e:]


def run(n, kind):
    t = 0.67590717125703
    H = log((1 + 3 * t) / (1 - t))
    e = 2**n
    s = 0.89
    r = t / s
    p = 0.5 * ((1 - r) / (1 + 3 * r)) ** 2
    K = (1 - 2 * p) ** 2 / (1 - (1 - 2 * p) ** 2)
    if kind == "mixed":
        W = randU(e)[:, :2]
        V = randU(e)[:, :2]
        E = lambda A: (W @ A @ W.conj().T + V @ A @ V.conj().T) / 2
        B = randU(e)
    elif kind == "embedded":
        E = lambda A: np.kron(A, np.diag([1] + [0] * (e // 2 - 1)))
        B = np.eye(e)
    else:
        E = lambda A: np.kron(A, np.eye(e // 2) * 2 / e)
        B = np.eye(e)
    psi = np.block([[E(np.outer(I[i], I[j])) for j in range(2)] for i in range(2)]) / 2
    rho = noise(psi, n, t, True)
    R = noise(psi, n, s, True)
    tau = marginal(rho)
    assert op(noise(R, n, r, True) - rho) < TOL
    A = logm(rho)
    Q = rho
    V = 0.0
    Dsum = 0.0
    groups = [list(range(n))] if n < 4 else [[0, 1], [2, 3]]
    for g in groups:
        for i in range(1, len(g)):
            row = [swap(n, g[i], g[j]) for j in range(i + 1)]
            Qnew = average(Q, row)
            assert op(average(Qnew, row) - Qnew) < TOL
            L = op(A - average(A, row))
            assert L <= 2 * H * i / (i + 1) + TOL
            V += L**2
            Dsum += rel(Q, Qnew)
            assert n1(Q - Qnew) ** 2 <= 2 * rel(Q, Qnew) + TOL
            Q = Qnew
    assert V <= (25 / 9 if n == 3 else n / 2) * H**2 + TOL
    d = rel(rho, Q)
    assert abs(d - Dsum) < TOL
    assert d + rel(Q, rho) <= sqrt(2 * V * max(d, 0)) + TOL
    perms = list(permutations(range(n)))
    sigma = average(tau, perms, False)
    dB = rel(tau, sigma)
    assert d <= dB + 2 * log(2) + TOL
    M = np.kron(I, B).conj().T @ np.kron(P, np.eye(e // 2)) @ np.kron(I, B)
    F = trprod(M, rho)
    FQ = trprod(M, Q)
    assert FQ <= 0.75 + TOL
    if F >= 0.75:
        strong = 0.75 * log(0.75 / F) + 0.25 * log(0.25 / (1 - F))
        assert strong <= rel(Q, rho) + TOL
        assert strong <= sqrt(2 * V * (dB + 2 * log(2))) + TOL
    assert 0.25 * log(1 / (1 - F)) - log(2) <= rel(Q, rho) + TOL
    assert 0.25 * log(1 / (1 - F)) - log(2) <= sqrt(2 * V * (dB + 2 * log(2))) + TOL
    T = marginal(R)
    eta = n1(T - average(T, perms, False)) / 2
    if F >= 0.5:
        assert F <= 0.75 + 1.5 * sqrt(4 * K * (4 * F * (1 - F) + eta) + eta) + TOL
    zsum = 0
    zpsum = 0
    for axis in (X, Y, Z):
        observ = B.conj().T @ np.kron(axis, np.eye(e // 2)) @ B
        obs = noise(observ, n, r)
        obsP = average(obs, perms, False)
        z = trprod(R, np.kron(axis.T, obs))
        zp = trprod(R, np.kron(axis.T, obsP))
        assert z >= 2 * F - 1 - TOL
        assert trprod(T, obs @ obs) >= z * z - TOL
        assert abs(z - zp) <= 2 * sqrt(4 * K * (1 - z * z + eta) + eta) + TOL
        zsum += z
        zpsum += zp
    assert abs(F - (1 + zsum) / 4) < TOL
    assert abs(trprod(M, average(rho, perms)) - (1 + zpsum) / 4) < TOL
    print(f"n={n} {kind:>8} F={F:.6f} F_twirl={FQ:.6f} d={d:.6f} d_B={dB:.6f}")


if __name__ == "__main__":
    check_combinatorics()
    for n in (2, 3, 4):
        for kind in ("mixed", "embedded", "uniform"):
            run(n, kind)
    print("PASS permutation identities and finite-state numerical diagnostics")
