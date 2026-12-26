"""Combine the elliptic fibration in rStation 239 §4 with 236 §4.
Requires gmpy2. The search identifies permutations and simultaneous negations.
Usage: python3 hybrid.py 23 5 /path/to/236.zip
"""

import sys, json, zipfile, hashlib
from collections import Counter
from itertools import combinations
from math import gcd
from gmpy2 import mpq as Q, is_square, isqrt


def sq(x):
    return is_square(x.numerator) and is_square(x.denominator)


def radical(x):
    assert sq(x)
    return Q(isqrt(x.numerator), isqrt(x.denominator))


def add(P, T, A):
    if P is None:
        return T
    if T is None:
        return P
    x, y = P
    u, v = T
    if x == u and y == -v:
        return None
    m = (3 * x * x + A) / (2 * y) if x == u else (y - v) / (x - u)
    z = m * m - x - u
    return (z, m * (x - z) - y)


def generators(s):
    y = 27 * (s * s - 1) * (s * s - s + 1) * (s * s - 3 * s + 1)
    return (
        (-9 * s**4 + 21 * s * s - 18 * s + 9, y),
        (
            27 * s**4 - 15 * s * s - 18 * s + 9,
            27 * (s * s - 1) * (s * s + s + 1) * (5 * s * s - 5 * s + 1),
        ),
        (9 * s**4 - 18 * s**3 + 21 * s * s - 9, y),
    )


def orbit(s, L):
    P, R, T = generators(s)
    A = (
        -81 * s**8
        + 162 * s**7
        - 324 * s**6
        + 972 * s**5
        - 1485 * s**4
        + 972 * s**3
        - 324 * s**2
        + 162 * s
        - 81
    )
    B = P[1] ** 2 - P[0] ** 3 - A * P[0]
    assert 4 * A**3 + 27 * B**2 and all(y * y == x**3 + A * x + B for x, y in (P, R, T))
    # Basis -(Q1+Q2), Q1, Q3, adapted to the low-height section.
    U = add(P, R, A)
    U = (U[0], -U[1])

    def mult(p, n):
        out = {0: None}
        for i in range(1, n + 1):
            t = add(out[i - 1], p, A)
            out[i] = t
            out[-i] = (t[0], -t[1]) if t else None
        return out

    M, N, O = mult(U, 2 * L), mult(P, L), mult(T, L)
    for i in range(2 * L + 1):
        for j in range(0 if not i else -L, L + 1):
            a = add(M[i], N[j], A)
            for k in range(1 if not (i or j) else -L, L + 1):
                if i * i + 4 * (j * j + j * k + k * k) > 4 * L * L:
                    continue
                q = add(a, O[k], A)
                if q is None:
                    continue
                assert q[1] ** 2 == q[0] ** 3 + A * q[0] + B
                yield (i, j, k), q[0], P[0]


def quintuple(s, X, x1):
    # Recover 1/w by subtracting the X-coordinate of Q1 in (4.6).
    c1 = (s + 2) / s
    W = 1 / ((s * s + 1) * c1 - (s * s - 1)) + (X - x1) * (s * s + 1) / (
        36 * s * (1 - s**6)
    )
    c = (1 / W + s * s - 1) / (s * s + 1)
    t = s * (c - 1)
    r = t * (c * c + 3) / (2 * (1 - c * c - t * t))
    m = 2 * r + c
    u = (4 * r * r + 3 + m * m) / (4 * r * m)
    a = -(u * u - 1) * m / 2
    y = u + r * a
    vp, vm = (radical((y + sign) ** 2 - (r * r - 1) * a * a) for sign in (1, -1))
    v, w = (vp + vm) / 2, (vp - vm) / 2
    b, d = (v * v - 1) / a, (w * w - 1) / a
    center = a + b + d + 2 * a * b * d
    h = 2 * r * v * w
    return (a, b, d, center + h, center - h)


def coeff(F):
    # Product of (denominator + numerator*t), integer coefficients.
    e = [Q(1).numerator]
    for v in F:
        m, n = v.numerator, v.denominator
        e = (
            [e[0] * n]
            + [e[j] * n + e[j - 1] * m for j in range(1, len(e))]
            + [e[-1] * m]
        )
    s0, s1, s2, s3, s4, s5 = (e + [0] * 5)[:6]
    v, w = s1 - s5, s0 - s4
    a, b = s0 + s2 + s4, s1 + s3 + s5
    return w * w - 4 * s5 * b, 2 * v * w - 4 * (s0 * b + s5 * a), v * v - 4 * s0 * a


def roots(F):
    a, b, c = coeff(F)
    if a == 0:
        assert b or c
        return set() if not b else {Q(-c, b)}
    d = b * b - 4 * a * c
    assert is_square(d)
    l = isqrt(d)
    return {Q(-b + l, 2 * a), Q(-b - l, 2 * a)}


def allowed(x, F):
    return x and x not in F and all(sq(1 + x * t) for t in F)


def complete(F):
    p6 = {x for x in roots(F) if allowed(x, F)}
    r5 = set()
    for i in range(5):
        for x in roots(F[:i] + F[i + 1 :]):
            if x and x not in F and sq(1 + F[i] * x):
                assert allowed(x, F)
                r5.add(x)
    return p6, r5


def controls(archive):
    with zipfile.ZipFile(archive) as z:
        b = z.read("paper36_v6_witnesses.json")
    assert (
        hashlib.sha256(b).hexdigest()
        == "01545d4ce1784c286a0a078cd8536491bb6ca8473ff4547a99f15af292c255c9"
    )
    for r in json.loads(b)["new_almost_septuples"]:
        V = tuple(map(Q, r["entries"]))
        ((a, b),) = [(a, b) for a, b in combinations(V, 2) if not sq(1 + a * b)]
        F = tuple(x for x in V if x not in (a, b))
        P, U = complete(F)
        assert P & {a, b} and U & {a, b} and {a, b} <= P | U
    print("Recovered both endpoints on N18-N23", flush=True)


def signature(F):
    keys = tuple(sorted(F))
    return min(keys, tuple(-v for v in reversed(keys)))


def search(H, L):
    res = Counter()
    seen = set()
    for m in range(2, H + 1):
        for n in range(1, m):
            if gcd(m, n) != 1:
                continue
            for sign in (1, -1):
                s = Q(sign * m, n)
                res["fibres"] += 1
                for vec, X, x1 in orbit(s, L):
                    res["tested"] += 1
                    try:
                        F = quintuple(s, X, x1)
                    except ZeroDivisionError:
                        res["pole"] += 1
                        continue
                    if not all(F) or len(set(F)) != 5:
                        res["degenerate"] += 1
                        continue
                    assert all(sq(1 + x * y) for x, y in combinations(F, 2))
                    key = hashlib.sha256(
                        ",".join(map(str, signature(F))).encode()
                    ).digest()
                    if key in seen:
                        res["repeated"] += 1
                        continue
                    seen.add(key)
                    if any(
                        (a + b - c) ** 2 == 4 * (1 + a * b)
                        for a, b, c in combinations(F, 3)
                    ):
                        res["has_R3"] += 1
                        continue
                    if not coeff(F)[2]:
                        res["has_R5_only_filter"] += 1
                        continue
                    assert sum(not coeff(C)[2] for C in combinations(F, 4)) >= 2
                    res["retained"] += 1
                    P, U = complete(F)
                    res["roots"] += len(roots(F))
                    res["P6"] += len(P)
                    res["R5"] += len(U)
                    for a, b in combinations(P | U, 2):
                        res["21" if sq(1 + a * b) else "20"] += 1
                    if P or U:
                        print(
                            "HIT",
                            s,
                            vec,
                            list(map(str, F)),
                            list(map(str, P)),
                            list(map(str, U)),
                            flush=True,
                        )
        if m % 5 == 0:
            print("at", m, dict(res), flush=True)
    print("H,L", H, L, "totals", dict(res))


if __name__ == "__main__":
    assert __debug__
    controls(sys.argv[3])
    search(*map(int, sys.argv[1:3]))
