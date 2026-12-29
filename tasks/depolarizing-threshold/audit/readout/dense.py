"""Dense Pauli/Stinespring comparison independent of scalar reduction for b=2,3."""

from itertools import product

import numpy as np

from sharp_check import bracket


def kron(arr):
    out = 1.0
    for a in arr:
        out = np.kron(out, a)
    return out


I = np.eye(2)
P = np.array([I, [[0, 1], [1, 0]], [[0, -1j], [1j, 0]], np.diag([1, -1])])


def test(n):
    q = float(bracket(n, 19)[1])
    k = np.sqrt(3 / q - 3)
    t = 1 - 4 * q / 3
    D = (k * k + 1) / 2
    d = (k * k + 1) * (k * k - 3) / (4 * k * k)
    c = (k - 1) ** 2 / 4
    a = c * (k + 3) / (2 * k)
    e = 1 / (D**n - 1)
    w0 = (1 + D) / (2 * c) - 1
    w1 = (d - 1) / (2 * a) - 1
    xi = (c - np.sqrt(1 - e * (D - 1))) / (c * w0)
    zeta = 2 * e - xi
    w = (k * k + 3) / (4 * k * k)
    top = c**n * (1 + 2 * e + zeta * n * w0) - e * (D**n + 1)
    mu = np.array([(1 + 3 * t) / 4] + [(1 - t) / 4] * 3)
    f = np.sqrt(mu)
    V = (f[:, None, None] * P).transpose(1, 0, 2).reshape(8, 2)
    s = 2 * (f[0] * f[1] + mu[1])
    M = np.zeros((4, 4, 4), dtype=complex)
    C = np.zeros_like(M)
    for i, j, h in product(range(4), repeat=3):
        q = np.trace(P[i] @ P[j] @ P[h]) / 2
        M[i, j, h] = q * f[j] / f[h]
        C[i, j, h] = q.conj() * (t / s if i else 1)
    Mdag = M.transpose(0, 2, 1).conj()
    W = (M + Mdag) / 2 - C

    def column(mat):
        return np.hstack([np.kron(I, mat[i]) @ V for i in range(4)])

    right = np.hstack([np.kron(p, np.eye(4)) @ V for p in P])
    assert np.allclose(right, column(M), rtol=0, atol=1e-12)
    assert np.allclose(V.conj().T @ column(C), V.conj().T @ right, rtol=0, atol=1e-12)
    assert np.allclose(V.conj().T @ column(W), 0.0, rtol=0, atol=1e-12)
    G = right.conj().T @ right
    GT = G.reshape(4, 2, 4, 2).transpose(2, 1, 0, 3).reshape(8, 8)
    sq, vec = np.linalg.eigh(G)
    H = (vec / sq**0.5) @ vec.conj().T
    rev = H @ GT @ H
    cview, mview, rview, wview = [column(y) @ H for y in (C, M, Mdag, W)]
    L = (1 + 2 * e) * kron([cview] * n) - e * (kron([mview] * n) + kron([rview] * n))
    for j in range(n):
        L += zeta * kron([wview if a == j else cview for a in range(n)])
    L -= top / (c * w0) ** n * kron([wview] * n)
    defect = (1 + e) * np.eye(8**n) - e * kron([rev] * n) - L.conj().T @ L
    val = np.linalg.eigvalsh(defect)
    predicted = []
    for lab in product([0, 0, 1, 1, 1, 1, 2, 2], repeat=n):
        i = lab.count(1)
        j = lab.count(2)
        z = D**i * d**j
        m = (-1) ** j
        l = c**i * a**j * (1 + 2 * e + zeta * (i * w0 + j * w1)) - e * (z + m)
        if i + j == n:
            l -= top * (-w) ** j
        predicted.append(1 + e * (1 - m * z) - l * l)
    discrepancy = np.max(np.abs(np.sort(predicted) - val))
    assert min(v for v in val if v > 1e-8) > 0.01
    print(f"PASS dense Stinespring b={n} spectrum, tolerance 1e-10")
    assert discrepancy < 1e-10 and val[0] >= -1e-10


def run():
    for n in (2, 3):
        test(n)


if __name__ == "__main__":
    run()
