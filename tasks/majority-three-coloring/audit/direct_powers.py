"""Recompute the affine envelopes by direct powers and summation by parts."""

from math import lcm, factorial
from fractions import Fraction as R
import itertools

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def tail(n, r):  # complementary sum via direct recursion
    a = [1]
    for _ in range(n):
        a = [2 * a[0]] + [2 * x + y for x, y in zip(a[1:], a)] + [a[-1]]
    return 1 - R(sum(a[:r]), 3**n)


def audit(k, s, h, n, U, V):
    U, V = R(U, 10**7), R(V, 10**7)
    p = tail(k, s + 1)
    dangerous = sum(
        R(factorial(k), factorial(i) * factorial(j) * factorial(k - i - j) * 3**k)
        for i in range(s + 1, k + 1)
        for j in range(k - i + 1)
        if max(j, k - i - j) >= s + 2 - h
    )
    val = p * U + dangerous
    assert n * val < 1
    D = 10**30
    qs = [1 - tail(k - 1, s - j) / 3 for j in range(h)]
    # Sum by parts twice using first and mixed differences of the score.
    b = [R(1, 1 + z) for z in range(2 * h + 1)]
    l = lcm(*range(1, 2 * h + 2))
    mono = [int(l * (b[i + h] - b[i + h + 1])) for i in range(h)]
    pair = [int(l * (b[i] - 2 * b[i + 1] + b[i + 2])) for i in range(2 * h - 1)]
    best = R(5)
    cases = 0
    for r in itertools.count():
        line = U + V * (r - k)
        if line >= 1:
            break
        # The numerator of a CDF rounded up on the grid with denominator D.
        F = [D - (D * a.numerator**r // a.denominator**r) for a in qs]
        cost = (
            R(1, 1 + 2 * h)
            + R(2 * sum(x * y for x, y in zip(mono, F)), l * D)
            + R(
                sum(
                    pair[i + j] * x * y
                    for i, x in enumerate(F)
                    for j, y in enumerate(F)
                ),
                l * D**2,
            )
        )
        assert cost <= line, (r, k)
        if best > line - cost:
            best, at = line - cost, r
        cases += 1

    print(
        "verified",
        k,
        n,
        cases,
        "slack",
        float(best),
        "at",
        at,
        "expected bound",
        float(n * val),
        flush=True,
    )
    return cases


params = [
    (73, 36, 8, 4874, 1259385, 7751),
    (72, 35, 8, 2653, 1488561, 10630),
    (71, 34, 7, 1430, 1800884, 14674),
    (70, 33, 6, 763, 2226902, 20304),
    (69, 32, 6, 406, 2796373, 28033),
    (68, 31, 5, 217, 3546418, 37178),
    (67, 30, 4, 118, 4484970, 46613),
]
print(sum(audit(*r) for r in params))
