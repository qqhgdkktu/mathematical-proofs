"""Find ten exact quadratic identities for Kummer duplication."""

import os, sys, csv, json
from math import prod
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

src = Path(os.environ["S"])
sys.path.insert(0, str(src))
import from_flynn as fn

fn.D = src / "flynn"
from cypari2 import Pari

p = Pari()
p.allocatemem(128000000, silent=True)


def slopes(s, i):
    r = next(k for k in csv.DictReader(open(src / "cases.csv")) if k["id"] == s)
    return [Q(r["t" + j]) for j in i]


def conv(f, g):
    out = [0] * (len(f) + len(g) - 1)
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            out[i + j] += a * b
    return out


def mul(L):
    f = [1]
    for g in L:
        f = conv(f, g)
    return f


def identities(s, I):
    T = slopes(s, I)
    k = int(p.core(prod(t.denominator for t in T)))
    L = [(t.denominator, t.numerator) for t in T] + [(k, 0)]
    f = mul(L)
    cert = json.loads(Path(__file__).with_name(s + "-dup.json").read_text())
    assert cert["f"] == f
    D = {
        i: {tuple(map(int, k)): v for k, v in row.items()}
        for i, row in enumerate(cert["delta"])
    }
    assert sorted(D) == list(range(4)) and all(
        len(k) == 4 and sum(k) == 4 for row in D.values() for k in row
    )
    if os.environ.get("FLYNN"):
        fn.D = Path(os.environ["FLYNN"])
        assert D == fn.forms(f)[1]
    X, Y, Z, W = map(p, ["x", "y", "z", "w"])
    # all calculations dehomogenized at X=1
    d = [
        sum(c * Y ** v[1] * Z ** v[2] * W ** v[3] for v, c in D[i].items())
        for i in range(4)
    ]
    H = (
        2 * f[0]
        + f[1] * Y
        + 2 * f[2] * Z
        + f[3] * Y * Z
        + 2 * f[4] * Z**2
        + f[5] * Y * Z**2
    )
    G = prod(a * a + a * b * Y + b * b * Z for a, b in L)
    U = Y**2 - 4 * Z
    den = p.divrem(H**2 - 4 * G, U, Y)
    assert den[1] == 0
    K = W**2 * U - 2 * W * H + den[0]
    cf = lambda v, j: v.polcoef(j, W)
    basis = []
    Lnorm = 0
    for pair in combinations(range(5), 2):
        A = mul([L[i] for i in (*pair, 5)])
        B = mul([L[i] for i in range(5) if i not in pair])
        # H - g(x1)h(x2)-g(x2)h(x1)=U*(a+bY+cZ).
        a = -A[2] * B[0] - A[0] * B[2]
        b = -A[3] * B[0] - A[0] * B[3]
        c = -A[3] * B[1] - A[1] * B[3]
        Lnorm = max(Lnorm, 1 + abs(a) + abs(b) + abs(c))
        F = d[3] - a * d[0] - b * d[1] - c * d[2]
        assert cf(F, 4) == 1
        e = cf(F, 3) / 2
        h = (cf(F, 2) - e**2) / 2
        l = 2 * e * h - cf(F, 1)
        m = e * U + 2 * H
        r = l / m
        assert p.type(r) in ["t_INT", "t_FRAC"] or r == p(str(r)).subst(Y, 0).subst(
            Z, 0
        ), r
        q = W**2 + e * W + h - r * U / 2
        assert F - q**2 == r * K
        V = [
            q.polcoef(i, Y).polcoef(j, Z).polcoef(l, W)
            for i in range(3)
            for j in range(3 - i)
            for l in range(3 - i - j)
        ]
        assert (
            sum(
                v * Y**i * Z**j * W**l
                for v, (i, j, l) in zip(
                    V,
                    [
                        (i, j, l)
                        for i in range(3)
                        for j in range(3 - i)
                        for l in range(3 - i - j)
                    ],
                )
            )
            == q
        )
        basis.extend(V)
    M = p.matrix(10, 10, basis)
    inv = M ** (-1)
    g = int(p.denominator(inv))
    Mnorm = max(sum(abs(int(inv[i, j] * g)) for j in range(10)) for i in range(10))
    Dnorm = max(sum(abs(z) for z in d.values()) for d in D.values())
    assert all(
        int(inv[i, j] * g) == inv[i, j] * g for i in range(10) for j in range(10)
    )
    print(
        s,
        "f",
        f,
        "deltaNorm",
        Dnorm,
        "Lnorm",
        Lnorm,
        "den",
        g,
        "maxInv",
        Mnorm,
        flush=True,
    )
    assert Mnorm < 10**82 and Lnorm < 10**24 and Dnorm < 10**81 and abs(f[5]) < 10**21
    exponents = [l for i in range(3) for j in range(3 - i) for l in range(3 - i - j)]
    scaled = max(
        (sum(abs(int(inv[i, j] * g)) for j in range(10)) + Lnorm**e - 1) // (Lnorm**e)
        for i, e in enumerate(exponents)
    )
    print("weighted inverse bound", scaled)
    return f, scaled, Lnorm, Dnorm


if __name__ == "__main__":
    for s, I in [("S0836", "12356"), ("S1007", "12456"), ("S3237", "12356")]:
        identities(s, I)
