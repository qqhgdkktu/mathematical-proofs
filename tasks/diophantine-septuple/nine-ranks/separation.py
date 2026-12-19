"""Finite certificates for the nine isogeny classes. Python standard library."""

from fractions import Fraction as F
from itertools import combinations
from math import isqrt, prod
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "quartic13"))
from orbit import P, S, add, anchors, dE, mul, point, prime, red

if not __debug__:
    raise RuntimeError("Enable assertion checks")

t = (*anchors, F(0))
sigma = [2, 3, 5, 7, 11, 13, 17, 19, 23]


def val(x, p):
    assert x
    a, b = x.numerator, x.denominator
    e = 0
    while a % p == 0:
        a //= p
        e += 1
    while b % p == 0:
        b //= p
        e -= 1
    return e


def unit_outside(x, primes):
    a = abs(x.numerator * x.denominator)
    assert a
    for p in primes:
        while a % p == 0:
            a //= p
    return a == 1


def rational_square(x):
    return (
        x >= 0
        and isqrt(x.numerator * x.denominator) ** 2 == x.numerator * x.denominator
    )


def params(j):
    a, d = t[0], t[j]
    b, c = (x for x in t if x not in (a, d))
    e, f = ((x - a) / (x - d) for x in (b, c))
    w = 4 / ((1 - e) * (1 - f))
    return a, d, b, c, e, f, w


def field_data():
    for j, (i, ell, m) in enumerate([(105, 33, 21), (-14, -11, 7), (-6, 15, -3)], 1):
        a, d, b, c, e, f, w = params(j)
        for x, y in zip(
            (e, f, (1 - f) / (1 - e), e * f), (i, ell, m, (385, 154, -10)[j - 1])
        ):
            assert rational_square(x / y)
        for count in range(1, 4):
            assert not any(
                rational_square(prod(v)) for v in combinations([i, ell, m], count)
            )
        trace = 2 * w * (e + f)
        norm = w * w * (e - f) ** 2
        assert unit_outside(norm, sigma) and unit_outside(trace.denominator, sigma)
        print(f"0{j}: trace {trace}, norm {norm}")
        if j == 2:
            assert (val(trace, 5), val(norm, 5), val(trace, 7), val(norm, 7)) == (
                -4,
                -6,
                0,
                0,
            )
        if j == 3:
            assert (val(trace, 11), val(norm, 11), val(trace, 5), val(norm, 5)) == (
                -2,
                -2,
                -2,
                -4,
            )


def form(n, p):
    x, y = mul(n, P)
    assert val(x, p) < 0
    return -x / y


def residues():
    for p, n, e in ((5, 2, 1), (7, 6, 2)):
        assert val(form(n, p), p) == e
        for h in range(1, n, 2):
            for k in (1, 2):
                X, Y = add(mul(h, P), mul(k, S))
                assert X.denominator % p and Y.denominator % p
                assert red(X * (5 if p == 5 else 1) / 1485, p) == (2 if p == 5 else 1)
    assert [red(x, 7) for x in t] == [1, 6, 6, 0]
    assert [red(5 * x, 5) for x in t] == [0, 2, 0, 0]
    print("Both nonzero shifts: 5u = 2 mod 5 and u = 1 mod 7")


def order(p, n):
    assert prime(p) and dE * 1485 % p
    A = point(P, p)
    assert mul(n, A, p) is None
    for d in range(1, n):
        if n % d == 0:
            assert mul(d, A, p) is not None
    return A


def shifts():
    assert mul(3, S) is None
    assert unit_outside(dE * 1485, sigma)
    A = order(103, 4)
    B = order(41, 12)
    assert point(S, 41) == mul(8, B, 41)
    labels = {3: 1, 5: 1, 7: 2, 9: 2}
    for h, k in labels.items():
        assert (h + 8 * k) % 12 in (1, 11)
    assert A[0] == 0
    z = [add(P, mul(k, S))[0] / 1485 for k in (1, 2)]
    assert set(z) == {F(-32, 45), F(13, 20)}
    for x, y in combinations(t + tuple(z), 2):
        assert unit_outside(x - y, sigma)
    den = mul(12, P)[0].denominator
    D = isqrt(den)
    assert D * D == den and all(D % p == 0 for p in sigma)
    s, b = S
    slope = 3 * s * s + 1202 * s - 4469256
    assert D > max(abs(s - x) for x in (-2673, 972, 1100))
    assert (
        slope == 2127384 and F(slope, D) + F(2 * b * b, D * D) + F(6 * b, isqrt(D)) < 1
    )
    print("Orders at 103 and 41: 4, 12. Denominator root:", D)


def tate():
    p = 103
    m = p * p
    a, d, b, c, e, f, w = params(1)
    tau = red(form(4, p), m)
    du = red(F(2 * P[1] * tau, 1485), m)
    assert (tau, du) == (9785, 4326)
    assert red(mul(5, P)[0] / 1485, m) == du
    z = 514
    assert z * z % m == red(e * f, m)
    x, y = [red(w * (e + f + 2 * s * z), m) for s in (1, -1)]
    assert (x, y) == (m - 4, 624)
    possible = []
    for n in range(p):
        u = du * n % m
        v = red((u - b) * (u - c) / ((u - a) * (u - d)), m)
        ratio = (x + v) ** 3 * pow(y + v, -3, m) * y * pow(x, -1, m) % m
        test = pow(ratio, 102, m)
        assert test == (1 + 103 * (57 + 41 * n)) % m
        if test == 1:
            possible.append(n)
    assert possible == [79]
    print(
        "Tate test at 103: n =", possible, "mod 103, h = 317 mod 412 after sign choice"
    )


def reduction(p, n, k, H):
    a, d, b, c, e, f, w = params(1)
    A = order(p, n)
    z = next(i for i in range(1, p) if i * i % p == red(e * f, p))
    for h in H:
        X, _ = add(mul(h, A, p), mul(k, point(S, p), p), p)
        u = red(F(X, 1485), p)
        R = (u - a) * (u - d) / ((u - b) * (u - c))
        ts = [red(w * (e + f + 2 * s * z) * R, p) for s in (1, -1)]
        traces = []
        for T in ts:
            assert T and (T + 4) % p
            B = pow(T + 4, -1, p)
            traces.append(
                -sum(
                    {0: 0, 1: 1, p - 1: -1}[pow(x * (x * x + x + B), (p - 1) // 2, p)]
                    for x in range(p)
                )
            )
        ds = [r * r - 4 * p for r in traces]
        assert (
            all(r % p for r in traces) and max(ds) < 0 and not rational_square(prod(ds))
        )
        print(f"p={p}, h={h}, u={u}, T={ts}, traces={traces}, discriminants={ds}")


if __name__ == "__main__":
    field_data()
    residues()
    shifts()
    tate()
    reduction(61, 8, 1, [1, 3, 5, 7])
    reduction(8573, 206, 0, [317])
