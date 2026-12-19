"""Independent audit of all 4096 dyadic disks modulo 2^15.

Use values of each quadratic at n=0,1,2. Equal residues at the three points
give the same residue for every integer n by the Newton polynomial formula,
and then for n in Z_2 by continuity. No recursive witness partition.
"""

from collections import Counter
from itertools import product

if not __debug__:
    raise RuntimeError("Enable assertion checks.")

B = 84
M = 1 << B


def rat(a, b):
    return a * pow(b, -1, M) % M


def root(x):
    values = [1]
    for j in range(2, B):
        values = [
            z
            for t in values
            for z in [t, t + (1 << j)]
            if (z * z - x) % (1 << (j + 1)) == 0
        ]
    assert len(values) == 2 and len({z % (M // 2) for z in values}) == 1
    return values[0]


def ord2(x):
    x %= M
    return (x & (-x)).bit_length() - 1 if x else B


def cls(x):
    w = ord2(x)
    assert w + 3 <= B
    return w % 2, (x >> w) % 8


def mul(a, b):
    return (a[0] + b[0]) % 2, (a[1] * b[1]) % 8


e, f = rat(375, 343), rat(275, 243)
r, s = root(e), root(f)
a, d = rat(-55, 9), rat(-27, 5)
assert a % 1024 == 449 and d % 1024 == 609 and ord2(a - d) == 5


def models(R, S, u):
    G, H = u - a, u - d
    J = (R * S * H - G) % M
    D = (1 - R) * (1 - S) * (a - d) % M
    A = (-2 * D * J) % M
    B = (D * D * (e * H - G) * (f * H - G)) % M
    F = (A * A - 4 * B) % M
    assert (F - 4 * D * D * G * H * (R - S) ** 2) % M == 0
    return ((A, B), ((-2 * A) % M, F))


xs = [0] + [k << i for k in range(1, 256, 2) for i in [15, 16, 14, 17]]


def check(R, S, u):
    ms = [models(R, S, u + n * (1 << 15)) for n in range(3)]
    groups = [{(0, 1)}, {(0, 1)}]
    for x in xs:
        for i in (0, 1):
            values = [(x * (x + m[i][0]) + m[i][1]) % M for m in ms]
            w = ord2(values[0])
            if w + 3 > B or min(ord2(z - values[0]) for z in values[1:]) < w + 3:
                continue
            c = cls(values[0])
            if x and c != cls(x):
                continue
            groups[i].update({mul(t, c) for t in groups[i]})
        assert len(groups[0]) * len(groups[1]) <= 8
        if len(groups[0]) * len(groups[1]) == 8:
            return len(groups[0]).bit_length() - 1
    raise AssertionError((R, S, u))


analytical = {a % 1024: [5, 14, 6, 1], d % 1024: [5, 2, 10, 1]}
counts = Counter()
for u in range(1, 1 << 15, 8):
    if u % 1024 in analytical:
        classes = [cls(models(R, S, u)[1][0]) for R, S in product([r, -r], [s, -s])]
        assert classes == [cls(v) for v in analytical[u % 1024]]
        assert u % 32 != 17
        counts["analytic"] += 1
        continue
    e1 = ord2(u - a)
    e2 = ord2(u - d)
    assert max(e1, e2) < 10
    for R, S, target in [(r, s, 5), (-r, -s, 1)]:
        A1, F = models(R, S, u)[1]
        assert cls(A1) == cls(target)
        assert ord2(F) - 2 * ord2(A1) == e1 + e2
    mixed = check(r, -s, u) + check(-r, s, u)
    parity = (mixed + int((e1 + e2) % 2 == 0)) % 2
    assert parity == int(u % 32 != 17)
    counts["ordinary odd" if parity else "ordinary even"] += 1
print(dict(counts))
assert counts == Counter({"analytic": 64, "ordinary odd": 3008, "ordinary even": 1024})
