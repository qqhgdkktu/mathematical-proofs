"""Small independent dense tests of the signed PPT estimator."""

from itertools import product

import numpy as np

rng = np.random.default_rng(75528)


def close(a, b):
    return np.allclose(a, b, rtol=0, atol=1e-11)


I = np.eye(2)
P = np.array([I, [[0, 1], [1, 0]], [[0, -1j], [1j, 0]], np.diag([1, -1])])
ep = np.array(
    [
        [
            [round(np.trace(P[i] @ P[j] @ P[k]).imag / 2) for k in range(1, 4)]
            for j in range(1, 4)
        ]
        for i in range(1, 4)
    ]
)


def kron(*arr):
    result = np.ones((1, 1))
    for item in arr:
        result = np.kron(result, item)
    return result


def op(x):
    return float(abs(np.linalg.eigvalsh(x)).max())


def pt(x, n, m):
    order = list(range(2 * n))
    for j in range(n):
        if (m >> j) & 1:
            order[j], order[j + n] = order[j + n], order[j]
    return x.reshape((2,) * (2 * n)).transpose(order).reshape(x.shape)


def trial(t, boundary=False):
    a, b = (1 + 3 * t) / 4, (1 - t) / 4
    al, be = a + b, 2 * b
    d = 1 - t * t / al
    v = t / d
    u = 2 * np.sqrt(a * b) * v / al
    if boundary:
        u = (2 * np.sqrt(a * b) * t + np.sqrt(al * be * (d - t * t))) / (al * d)
        v = (t - 2 * np.sqrt(a * b) * u) / be
    lam = al * u * u + be * v * v
    ga = 2 * u * v * np.sqrt(a * b) + b * (u * u + v * v)
    r = (ga - t) / 2
    Bs = np.zeros((4, 4, 4), dtype=complex)
    Bs[0] = np.eye(4)
    for j in range(1, 4):
        Bs[j, 0, j] = Bs[j, j, 0] = u
        Bs[j, 1:, 1:] = -1j * v * ep[:, :, j - 1]
    Ks = np.sqrt([a, b, b, b])[:, None, None] * P
    V = np.transpose(Ks, (1, 0, 2)).reshape(8, 2)

    def ev(B):
        return V.conj().T @ np.kron(I, B) @ V

    block = np.block([[ev(x @ y) for y in Bs] for x in Bs])
    assert close(block[:2], np.concatenate([I] + list(t * P[1:]), axis=1))
    chk = np.block(
        [
            [
                I
                if i == j == 0
                else P[i] @ P[j] * (t if i * j == 0 else lam if i == j else ga)
                for j in range(4)
            ]
            for i in range(4)
        ]
    )
    assert close(block, chk)
    if t > 0.675130870566647:
        assert lam > 1
        print(f"PASS one-site second moment >1 for t={t}")
        return
    assert t - 1e-14 <= ga <= lam + 1e-14 and lam <= 1 + 1e-14
    if boundary:
        assert abs(lam - 1) < 1e-13 and r >= 7 * (t - 2 / 3) - 1e-13
    for n in (1, 2, 3):
        prod = list(product(range(4), repeat=n))
        dim = 2**n
        pauli = np.array([kron(*(P[i] for i in word)) for word in prod])
        lifts = np.array([kron(*(Bs[i] for i in word)) for word in prod])
        errors = np.array([kron(*(Ks[i] for i in word)) for word in prod])
        Vn = errors.transpose(1, 0, 2).reshape(dim * dim**2, dim)

        def evn(C):
            return Vn.conj().T @ np.kron(np.eye(dim), C) @ Vn

        for z in range(7):
            H = rng.standard_normal((dim, dim)) + 1j * rng.standard_normal((dim, dim))
            _, q = np.linalg.eigh(H + H.conj().T)
            obs = q @ np.diag(rng.choice([-1, 1], size=dim)) @ q.conj().T
            if z == 0 and n == 2:
                obs = sum(np.kron(p, p) for p in P) / 2
            coeff = np.array([np.trace(x @ obs) / dim for x in pauli])
            C = np.einsum("i,ijk->jk", coeff, lifts)
            assert close(evn(C), sum(k @ obs @ k.conj().T for k in errors))
            expected = sum(
                r ** m.bit_count()
                * (1 - r) ** (n - m.bit_count())
                * op(pt(obs, n, m)) ** 2
                for m in range(1 << n)
            )
            top = op(evn(C @ C))
            assert top <= expected + 1e-11
            if n == 2 and z == 0:
                singlet = np.array([0, 1, -1, 0]) / np.sqrt(2)
                actual = (singlet @ evn(C @ C) @ singlet).real
                assert (
                    abs(actual - ((1 + 3 * lam**2) / 4 + 1.5 * (ga**2 - t**2))) < 1e-11
                )
    print(f"PASS one-site Gram and n≤3 transpose bound for t={t}, boundary={boundary}")


def run():
    for t in (2 / 3, 0.667, 0.675, 0.675130870566646, 0.6752, 0.68):
        trial(t)
        if t <= 0.675130870566646:
            trial(t, True)


if __name__ == "__main__":
    run()
