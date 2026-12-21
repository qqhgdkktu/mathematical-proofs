"""Integer certificate for CAPACITY-REPAIR.md. Run with Python 3.9+."""

from fractions import Fraction
from math import comb, floor, lcm

# e, cap h, order, intercept and slope in units of 10^-7.
ROWS = (
    (0, 8, 4874, 1259385, 7751),
    (1, 8, 2653, 1488561, 10630),
    (2, 7, 1430, 1800884, 14674),
    (3, 6, 763, 2226902, 20304),
    (4, 6, 406, 2796373, 28033),
    (5, 5, 217, 3546418, 37178),
    (6, 4, 118, 4484970, 46613),
)
UNIT = 10**7
SCALE = 10**18


def tail(n, lower):
    """Numerator over 3^n of the binomial tail with success probability 1/3."""
    return sum(comb(n, i) * 2 ** (n - i) for i in range(lower, n + 1))


def check(e, h, order, intercept, slope):
    k, s = 73 - e, 36 - e
    assert 0 < h <= s and 0 < slope and 0 < intercept < UNIT
    p = tail(k, s + 1)
    danger = 2 * sum(
        comb(k, i) * comb(k - i, j)
        for i in range(s + 1, k + 1)
        for j in range(s + 2 - h, k - i + 1)
    )
    den = 3**k
    cost = Fraction(intercept * p + UNIT * danger, UNIT * den)
    assert order * cost < 1

    # Lower round each (1-q_t)^r, giving a stochastically smaller capacity.
    keep = [den - tail(k - 1, s - t) for t in range(h)]
    survival = [SCALE] * h
    common = lcm(*range(1, 2 * h + 2))
    r = 0
    while (line := intercept + slope * (r - k)) < UNIT:
        suffix = [SCALE] + survival + [0]
        mass = [x - y for x, y in zip(suffix, suffix[1:])]
        assert min(mass) >= 0 and sum(mass) == SCALE
        total = sum(
            x * y * (common // (1 + i + j))
            for i, x in enumerate(mass)
            for j, y in enumerate(mass)
        )
        assert total * UNIT <= line * common * SCALE**2, (e, r)
        survival = [x * y // den for x, y in zip(survival, keep)]
        r += 1
    # From here the increasing line dominates 1.
    print(f"e={e}, h={h}, order={order}, comparisons={r}, "
          f"order * bound < {floor(order * cost * 10**8) + 1}/100000000")
    return r


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    assert [row[0] for row in ROWS] == list(range(7))
    print("PASS, total comparisons", sum(check(*row) for row in ROWS))
