"""First variation with torsion base on the elliptic factor."""

import math
from fractions import Fraction as Q
from itertools import combinations
from elliptic import T, P, G, roots
import arithmetic as k
from arithmetic import rs, disc, dE, primitive, theta, pair, mult, red

U, V, L = -37440, 43680, 641641029120
P0 = (U, L)
w1 = U + V * T[2]


def sqrtq(q):
    s = Q(math.isqrt(q.numerator), math.isqrt(q.denominator))
    assert s * s == q
    return s


P1 = (w1, sqrtq(math.prod(w1 - r for r in rs)))
J0, J1 = theta(U), theta(w1)
J2, J3 = pair(P0, P1), pair(P0, (w1, -P1[1]))
E0 = (1, P[0])
EG = (1, G[0])


def jx(x):
    return theta(U + V * x)


def ex(x):
    return (1, P[0] + 1680 * x)


def model():
    assert all(sqrtq(1 + a * b) >= 0 for a, b in combinations(T, 2))
    for J, S, u, b, c in [
        (rs, (0, 1, 3, 4, 5), U, V, L),
        (roots, (0, 1, 4), P[0], 1680, P[1]),
    ]:
        assert (
            tuple(u - b / T[i] for i in S) == J and math.prod(u - r for r in J) == c * c
        )
    assert k.dup(k.O) == k.O
    for x in range(9):
        F = math.prod(x - r for r in rs)
        assert k.dup(theta(x))[:3] == (4 * F, 8 * x * F, 4 * x * x * F)


def heights():
    vals = [J0, J1, J2, J3, E0, EG]
    out = []
    for v in vals:
        Z = primitive(v)
        g = math.gcd(*k.dup(Z))
        c = {}
        for l in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 103]:
            if g % l == 0:
                x = k.exact(k.dup, Z, l, len(v) == 2)[0]
                c[l] = x
                while g % l == 0:
                    g //= l
        assert g == 1
        out.append(c)
    return out


def group_orders(l):
    chi = [0] + [1 if pow(i, (l - 1) // 2, l) == 1 else -1 for i in range(1, l)]
    ns = chi.index(-1)
    g = [x % l for x in rs]
    assert (disc * dE) % l
    e = l + 1 + sum(chi[math.prod(x - w for w in roots) % l] for x in range(l))
    q1 = l + 1 + sum(chi[math.prod(x - w for w in g) % l] for x in range(l))
    q2 = (
        l * l
        + 1
        + sum(
            chi[math.prod((x - w) ** 2 - ns * y * y for w in g) % l]
            for x in range(l)
            for y in range(l)
        )
    )
    return (q1 * q1 + q2) // 2 - l, e


def slope(l, mu):
    m = l * l
    N, M = group_orders(l)
    assert (N * M * V * L * P[1] * G[1] * 1680) % l
    assert red(P1[1], l)

    def ll(a):
        x = red(a, m)
        assert x % l
        return ((1 - pow(x, l - 1, m)) // l) % l

    def loc(v):
        n = M if len(v) == 2 else N
        t = mult(v, n, m)
        assert not any(t[:-1])
        return ll(t[-1]) * pow(n, -2, l) % l

    def hh(v, c):
        return (loc(primitive(v)) - sum(red(a, l) * ll(q) for q, a in c.items())) % l

    H = [hh(v, c) for v, c in zip([J0, J1, J2, J3, E0, EG], mu)]
    h0, h1, hp, hm, he, hg = H
    assert he == 0 and (hp + hm - 2 * h0 - 2 * h1) % l == 0

    def theta_log(Q0):
        w, z = Q0
        v = mult(theta(w), N + 1, m)
        w = red(w, m)
        z = red(z, m)
        i, j, x, y = [t * pow(v[1], -1, m) % m for t in v]
        assert i == 0 and j == 1 and (x - w) % l == 0 and (y - w * w) % l == 0
        s = (x - w) // l * pow(z * N, -1, l) % l
        t = ((y - w * w) // l * pow(z * N, -1, l) - w * s) % l
        return red(Q(L, V), l) * s % l, red(Q(L, V**2), l) * (t - U * s) % l

    a0, b0 = theta_log(P0)
    a1, b1 = theta_log(P1)
    det = (a0 * b1 - a1 * b0) % l
    z, x = mult(EG, M + 1, m)
    r = (x * pow(z, -1, m) - G[0]) % m
    assert r % l == 0
    glog = r // l * pow(G[1] * M, -1, l) % l
    assert det * glog
    A = b1 * pow(det, -1, l) % l
    B = -b0 * pow(det, -1, l) % l
    jg = (2 * A * h0 + B * (hp - h0 - h1)) % l
    jl = (loc(jx(l)) - loc(jx(0))) % l
    el = (loc(ex(l)) - loc(ex(0))) % l
    for t in [-2, 3]:
        assert (loc(jx(t * l)) - loc(jx(0)) - t * jl) % l == 0
        assert (loc(ex(t * l)) - loc(ex(0)) - t * el) % l == 0
    return [
        l,
        N,
        M,
        [a0, b0, a1, b1, glog],
        H,
        [A, B],
        jg,
        jl,
        el,
        (jg - jl + 2 * el) % l,
    ]


if __name__ == "__main__":
    model()
    mu = heights()
    print(mu)
    for l, d in zip(
        [47, 53, 61, 67, 71, 79, 83, 89, 97], [8, 9, 27, 64, 19, 33, 46, 27, 63]
    ):
        row = slope(l, mu)
        assert row[-1] == d, (l, row)
        print(row)
