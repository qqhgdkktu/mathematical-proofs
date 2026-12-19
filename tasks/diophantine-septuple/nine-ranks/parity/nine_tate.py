"""Independent exact check of the local Selmer ratios by Tate's algorithm."""

from functools import lru_cache
from sage.all import QQ, ZZ, EllipticCurve, NumberField, polygen

if not __debug__:
    raise RuntimeError("Enable assertion checks.")

A0 = [0, 601, 0, -4469256, 2857971600]
E0 = EllipticCurve(QQ, A0)
P = E0(0, 53460)
S = E0(1296, 15876)
T = [-QQ(55) / 36, -QQ(27) / 20, QQ(5) / 9, QQ(0)]


@lru_cache(None)
def prepare(j):
    a, d = T[0], T[j]
    e, f = [(t - a) / (t - d) for t in T if t not in (a, d)]
    x = polygen(QQ, "x")
    K = NumberField((x * x - e - f) ** 2 - 4 * e * f, "u")
    w = K.gen()
    r, s = (w + (e - f) / w) / 2, (w - (e - f) / w) / 2
    assert (r * r, s * s) == (e, f)
    return K, r, s, e, f


def evaluate(j, u, primes):
    K, r, s, e, f = prepare(j)
    a, d = T[0], T[j]
    H, G = u - d, u - a
    D = (1 - r) * (1 - s) * (a - d)
    A = -2 * D * (H * r * s - G)
    B = D**2 * (e * H - G) * (f * H - G)
    curves = [
        EllipticCurve(K, [0, A, 0, B, 0]),
        EllipticCurve(K, [0, -2 * A, 0, A * A - 4 * B, 0]),
    ]

    def datum(E, p, v):
        t = E.local_data(v, proof=True, algorithm="generic")
        n = E.discriminant().valuation(v) - t.discriminant_valuation()
        assert n % 12 == 0
        return ZZ(t.tamagawa_number()).valuation(2) + (
            n // 12
        ) * v.residue_class_degree() * (p == 2)

    result = []
    records = {}
    for p in primes:
        vals = [
            1 + datum(curves[1], p, v) - datum(curves[0], p, v)
            for v in K.primes_above(p)
        ]
        result.append((sum(vals) - len(vals)) % 2)
        records[p] = sorted(vals)
    return result, records


if __name__ == "__main__":
    from nine import vector

    total = 0
    for h in range(3, 50, 2):
        data = []
        for k in (0, 1, 2):
            u = (h * P + k * S)[0] / 1485
            w = u.valuation(2)
            a = int(w == -2 and (4 * u - 17).valuation(2) < 5)
            b = int(w == 5)
            c, d = int(h % 5 in (1, 4)), int(h % 3 != 0)
            odd = (
                [[0, c, d, 0], [0, 1 - c, d, 0], [0, c, 0, 1]]
                if k == 0
                else [[0, 1, 1, 0], [0, 0, 1, 0], [0, 1, 0, 1]]
            )
            for j in (1, 2, 3):
                pi, ds = evaluate(j, u, [2, 3, 5, 7, 11])
                assert pi == [a if j == 1 else b, *odd[j - 1]], (h, k, j, pi, ds)
                data.append(sum(pi) % 2)
                total += 1
        assert tuple(data) == vector(h)
        print(h, "".join(map(str, data)), flush=True)
    print(total, "curves at five primes, every local parity agrees")
