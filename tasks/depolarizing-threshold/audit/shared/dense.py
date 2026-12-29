"""Dense tests on all Hermitian basis elements and their real Gram on up to three qubits."""

import os

for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[k] = "1"
from itertools import product

import numpy as np


def kron(array):
    out = 1.0
    for a in array:
        out = np.kron(out, a)
    return out


def test(t, n):
    P = np.array([np.eye(2), [[0, 1], [1, 0]], [[0, -1j], [1j, 0]], np.diag([1, -1])])
    a = (1 + 3 * t) / 4
    b = (1 - t) / 4
    l = a + b
    h = 2 * b
    d = 1 - t * t / l
    L = np.zeros((4, 4, 4), complex)
    L[0] = np.eye(4)
    for i in range(1, 4):
        L[i, 0, i] = L[i, i, 0] = 2 * np.sqrt(a * b) * t / (l * d)
        for j, k in product(range(1, 4), repeat=2):
            L[i, j, k] = -1j * t / d * (np.trace(P[i] @ P[j] @ P[k]).imag / 2)
    A = np.array(
        [[np.sqrt(a), 0, 0, np.sqrt(b)], [np.sqrt(a), 0, 0, -np.sqrt(b)]]
    ) / np.sqrt(l)
    B = np.array([[0, 1, 1j, 0], [0, 1, -1j, 0]]) / np.sqrt(2)
    C = np.linalg.solve(A @ A.T, np.array([[1.0, 0.5], [0.5, 1.0]])) @ A
    assert np.allclose(C @ A.T, [[1, 0.5], [0.5, 1]])
    coeffs = {2: [2, 4, 2], 3: [0, 4, 4, 0]}

    def lift(x, y):
        off = [i for i in range(n) if x[i] != y[i]]
        if len(off) <= 1:
            return kron(
                [np.einsum("iab,i->ab", L, P[:, r, s]) / 2 for r, s in zip(y, x)]
            )
        m = len(off)
        out = 0.0
        for mask in product([0, 1], repeat=m):
            mult = coeffs[m][sum(mask)] / 3
            if not mult:
                continue
            local = []
            for i, (r, s) in enumerate(zip(x, y)):
                if i not in off:
                    local.append((L[0] + (-1) ** r * L[3]) / 2)
                elif mask[off.index(i)]:
                    local.append(np.outer(C[r], B[s].conj()))
                else:
                    local.append(np.outer(B[r], C[s].conj()))
            out += mult * kron(local)
        return out * (t / (2 * np.sqrt(l * h))) ** m

    bits = list(product([0, 1], repeat=n))
    m = 2**n
    Ks = np.sqrt([a, b, b, b])[:, None, None] * P
    Kraus = np.array([kron(row) for row in product(Ks, repeat=n)])
    V = Kraus.transpose(1, 0, 2).reshape(m**3, m)
    base = np.array([[lift(r, s) for s in bits] for r in bits])
    assert np.allclose(base, base.transpose(1, 0, 3, 2).conj())
    assert np.allclose(sum(base[i, i] for i in range(m)), np.eye(m * m))
    pauli = np.array([kron(row) for row in product(P, repeat=n)])
    lifted = np.einsum("jab,abxy->jxy", pauli, base, optimize=True)
    view = V.reshape(m, m * m, m)
    col = np.einsum("jxy,ayb->bjax", lifted, view, optimize=True)
    bos = np.einsum("jac,cxb->bjax", pauli, view, optimize=True)
    first = np.einsum("ajbc,bcd->jad", col.conj(), view, optimize=True)
    target = np.einsum("ajbc,bcd->jad", bos.conj(), view, optimize=True)
    err = abs(first - target).max()
    assert err < 1e-12

    def gm(y):
        return np.einsum("bjax,bkax->bjk", y.conj(), y, optimize=True).real

    margin = gm(bos) - gm(col)
    bot = np.linalg.eigvalsh(margin).min()
    print("PASS numerical Gram and first moment", n, round(t, 11))
    assert bot > -2e-11


def run():
    for t, n in product((2 / 3, 0.67, 0.675130870566646), (1, 2, 3)):
        test(t, n)
