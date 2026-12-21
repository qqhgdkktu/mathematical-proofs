"""First moment baseline calculations for 73-outregular graphs on n vertices."""

from fractions import Fraction
from math import comb

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

p = Fraction(sum(comb(73, i) * 2 ** (73 - i) for i in range(37, 74)), 3**73)
assert 614 * p < 1 <= 615 * p


def balanced(n):
    s, t = divmod(n, 3)
    return sum(
        m
        * Fraction(
            sum(comb(m - 1, i) * comb(n - m, 73 - i) for i in range(37, 74)),
            comb(n - 1, 73),
        )
        for m in [s + 1] * t + [s] * (3 - t)
    )


assert all(balanced(n) < 1 for n in range(74, 967))
assert balanced(967) >= 1
print("PASS uniform 614 and equitable 966")
