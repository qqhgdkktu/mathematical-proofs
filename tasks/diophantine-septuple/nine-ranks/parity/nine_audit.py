"""Alternative check of the 2-adic witnesses by direct subset products.

Each unit square is enumerated modulo 8, independently of nine.py.
Products are tested by membership in the square set, with no class table.
"""

from itertools import product, combinations
import json
from pathlib import Path

if not __debug__:
    raise RuntimeError("Enable assertion checks.")

N = 192
M = 2**N
one, zero = (1, 0, 0, 0), (0, 0, 0, 0)


def rat(n, d=1):
    return n * pow(d, -1, M) % M


def order(a):
    a %= M
    return (a & -a).bit_length() - 1 if a else N


def times(v, a):
    return tuple((x * a) % M for x in v)


def plus(v, w):
    return tuple((x + y) % M for x, y in zip(v, w))


def minus(v, w):
    return tuple((x - y) % M for x, y in zip(v, w))


def lift(t):
    assert t % 8 == 1
    x = 1
    for i in range(3, N):
        if (x * x - t) % (2 ** (i + 1)):
            x += 2 ** (i - 1)
    assert (x * x - t) % M == 0
    return x


def audit(j, data):
    e = 2 if j == 2 else 4

    def pi(v):
        a, b, c, d = v
        if j == 2:
            return (2 * b, a, 2 * d, c)
        return (-10 * d, a + 20 * d, b - 14 * d, c + 4 * d)

    def divide(v):
        a, b, c, d = v
        assert a % 2 == 0
        if j == 2:
            assert c % 2 == 0
            return (b, a // 2, d, c // 2)
        D = rat(-a // 2, 5)
        return ((b - 20 * D) % M, (c + 14 * D) % M, (d - 4 * D) % M, D)

    def mul(v, w):
        if j == 2:
            a, b, c, d = v
            t = (-3 * c, -3 * d, a - c, b - d)  # omega*v
        else:
            t = pi(pi(v))
        basis = [v, pi(v), t, pi(t)]
        return tuple(sum(i * j for i, j in zip(w, row)) % M for row in zip(*basis))

    def val(v):
        return min(e * order(x) + i % e for i, x in enumerate(v))

    def reduced(v):
        return tuple(x % 8 for x in v)

    squares = {reduced(mul(u, u)) for u in product(range(8), repeat=4) if not val(u)}

    def square(v):
        n = val(v)
        assert n + 4 < N
        if n % 2:
            return False
        for _ in range(n):
            v = divide(v)
        assert val(v) == 0
        return reduced(v) in squares

    if j == 2:
        # omega = (-1 + sqrt(-11))/2
        R, S = (0, 4 * lift(rat(-1, 343)), 0, 0), (1, 0, 2, 0)
        E, F4, D = rat(-32, 343), -11, rat(20, 9)
    else:
        # 2s = -4 - (pi - 1)^2, r = -4(y^3+7y)/27
        R, S = times((-8, 10, -3, 1), rat(-4, 27)), (-5, 2, -1, 0)
        E, F4, D = rat(-32, 243), 15, 0
    assert mul(R, R) == times(one, E)
    assert mul(S, S) == times(one, F4)
    a, b = rat(-55, 9), rat(-27, 5)
    L = times(mul(minus(one, R), minus(times(one, 2), S)), a - D)
    L2 = mul(L, L)
    J = mul(R, S)
    # A=A0+A1 U. Direct product formulas for both quadratic linear coefficients.
    A0 = times(mul(L, minus(times(J, D), times(one, 2 * a))), 2)
    A1 = times(mul(L, minus(J, times(one, 2))), -2)
    f2 = times(mul(L2, mul(minus(times(R, 2), S), minus(times(R, 2), S))), 4)
    pairs = [
        (
            A0,
            A1,
            times(L2, (a - E * D) * (4 * a - F4 * D)),
            times(L2, (E - 1) * (4 * a - F4 * D) + (F4 - 4) * (a - E * D)),
            times(L2, (E - 1) * (F4 - 4)),
        ),
        (times(A0, -2), times(A1, -2), times(f2, a * D), times(f2, -a - D), f2),
    ]
    seen = set()
    rows = subsets = 0
    for tag, u, n, left, right in data:
        if tag != j:
            continue
        assert 0 < n <= 16 and 0 <= u < 2**n
        assert len(left) + len(right) == 6 and len(right) % 2 == int(u % 8 == 1)
        for t in range(u, 65536, 2**n):
            assert t not in seen
            seen.add(t)
        rows += 1
        for (c0, c1, b0, b1, b2), xs in zip(pairs, (left, right)):
            values = []
            for item in xs:
                x = tuple(item)
                z2 = b2
                z1 = plus(mul(x, c1), b1)
                z0 = plus(mul(x, plus(x, c0)), b0)
                v0 = plus(z0, times(plus(z1, times(z2, u)), u))
                v1 = times(plus(z1, times(z2, 2 * u)), 2**n)
                v2 = times(z2, 2 ** (2 * n))
                needed = val(v0) + 2 * e + 1
                assert needed < N and min(val(v1), val(v2)) >= needed
                if x != zero:
                    assert square(mul(x, v0))
                values.append(x if x != zero else v0)
            for k in range(1, len(xs) + 1):
                for part in combinations(values, k):
                    z = one
                    for y in part:
                        z = mul(z, y)
                    assert not square(z)
                    subsets += 1
    assert seen == {
        t
        for t in range(65536)
        if (t % 8 == 1 or t % 256 == 128) and (t - a) % 2048 and (t - b) % 2048
    }
    print(f"K_0{j}: {rows} disks, {6 * rows} witnesses, {subsets} nonsquare products.")


if __name__ == "__main__":
    data = json.loads((Path(__file__).parent / "data/nine.json").read_text())
    for j in (2, 3):
        audit(j, data)
