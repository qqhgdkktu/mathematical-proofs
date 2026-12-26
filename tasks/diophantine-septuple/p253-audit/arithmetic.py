"""Homogeneous Kummer arithmetic, specialized to S3892 from the V5 calculation."""

from fractions import Fraction as Q
from pathlib import Path
from itertools import combinations
from math import prod
import json, math
from elliptic import val as valuation

HERE = Path(__file__).resolve().parent
rs = (0, 3328, -127946, -94770, -89424)
disc = 256 * prod((u - v) ** 2 for u, v in combinations(rs, 2))
dE = 16 * prod((u - v) ** 2 for u, v in combinations((0, 128, -3645), 2))
a, b, c = 3517, -128 * 3645, 0
mod = 43**2


def coeffs(rs):
    c = [1]
    for r in rs:
        c = [u - r * v for u, v in zip([0] + c, c + [0])]
    return c + [0]


f = coeffs(rs)


def decode(d):
    return {tuple(map(int, k)): v for k, v in d.items()}


raw = json.loads((HERE / "special.json").read_text())
delta = {i: decode(d) for i, d in enumerate(raw["delta"])}
B = {
    (i, j): decode(raw["B"][str(min(i, j)) + str(max(i, j))])
    for i in range(4)
    for j in range(4)
}
assert len(delta) == 4
assert all(sum(k) == 4 and len(k) == 4 for d in delta.values() for k in d)
assert all(sum(k[:4]) == sum(k[4:]) == 2 and len(k) == 8 for d in B.values() for k in d)
assert all(P == {k[4:] + k[:4]: v for k, v in P.items()} for P in B.values())


def evaluate(P, z):
    return sum(c * math.prod(t**a for t, a in zip(z, k) if a) for k, c in P.items())


def biq(x, y):
    z = tuple(x) + tuple(y)
    return [[evaluate(B[i, j], z) for j in range(4)] for i in range(4)]


O = (0, 0, 0, 1)


def theta(x):
    return (0, 1, x, x * x)


def pair(A, C):
    x, y = A
    u, v = C
    s, t = x + u, x * u
    F0 = (
        2 * f[0] + f[1] * s + 2 * f[2] * t + f[3] * s * t + 2 * f[4] * t * t + s * t * t
    )
    return (1, s, t, Q(F0 - 2 * y * v, (x - u) ** 2))


def primitive(x):
    m = math.lcm(*(t.denominator for t in x))
    z = [int(t * m) for t in x]
    g = math.gcd(*z)
    return tuple(t // g for t in z)


def jdup(x):
    return tuple(evaluate(delta[i], x) for i in range(4))


def bq(v, w):
    if len(v) == 4:
        return biq(v, w)
    z, x = v
    Z, X = w
    h = (
        (x * X + b * z * Z) * (x * Z + z * X)
        + 2 * a * x * X * z * Z
        + 2 * c * z * z * Z * Z
    )
    return [
        [(x * Z - z * X) ** 2, h],
        [h, (x * X - b * z * Z) ** 2 - 4 * c * z * Z * (x * Z + z * X + a * z * Z)],
    ]


def dup(v):
    if len(v) == 4:
        return jdup(v)
    z, x = v
    return 4 * z * (x**3 + a * x * x * z + b * x * z * z + c * z**3), (
        x * x - b * z * z
    ) ** 2 - 4 * c * z * z * (2 * x * z + a * z * z)


def red(x, m=mod):
    return int(x.numerator) * pow(int(x.denominator), -1, m) % m


def mult(v, n, m=mod):
    v = tuple(red(x, m) for x in v)
    l = next(i for i, t in enumerate(v) if math.gcd(t, m) == 1)
    inv = pow(v[l], -1, m)
    d = len(v)
    C = {0: tuple([0] * (d - 1) + [1]), 1: v}

    def recur(j):
        if j in C:
            return C[j]
        r = j // 2
        if j % 2 == 0:
            w = tuple(t % m for t in dup(recur(r)))
        else:
            B = bq(recur(r + 1), recur(r))
            wl = B[l][l] * inv % m
            w = tuple((2 * B[l][i] - wl * v[i]) * inv % m for i in range(d))
            assert all(
                (2 * B[i][h] - w[i] * v[h] - v[i] * w[h]) % m == 0
                for i in range(d)
                for h in range(d)
            )
        assert math.gcd(*w, m) == 1
        C[j] = w
        return w

    return recur(n)


def sequence(fun, A, p, steps=15, prec=600):
    n = p**prec
    Z = [a % n for a in A]
    seq = []
    assert math.gcd(n, *Z) == 1
    for _ in range(steps):
        val = [z % n for z in fun(Z)]
        e = valuation(math.gcd(n, *val), p)
        if e == 0:
            break
        assert p**e < n
        n //= p**e
        Z = [a // (p**e) for a in val]
        seq.append(e)
    return seq


def exact(fun, z, p, ell=False):
    d = valuation(dE if ell else disc, p)
    M = max(2, d if ell else d * d // 3)
    steps = 1
    while 3 * 4**steps <= d * M * M:
        steps += 1
    seq = sequence(fun, z, p, steps, steps * d + 1)
    assert all(0 < a <= d for a in seq)
    lo = sum([Q(e, 4 ** (i + 1)) for i, e in enumerate(seq)], Q(0))
    hi = lo + Q(d, 3 * 4**steps) if len(seq) == steps else lo
    assert hi - lo < Q(1, M * M)
    result = ((lo + hi) / 2).limit_denominator(M)
    assert lo <= result <= hi
    return result, seq, d, M
