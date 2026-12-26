from fractions import Fraction as Q
from itertools import combinations as choose
from math import gcd, isqrt, lcm, prod

__all__ = ["A", "Q", "choose", "gcd", "isqrt", "lcm", "prod", "root", "square"]
if not __debug__:
    raise RuntimeError("Assertions must be enabled.")
A = tuple(
    map(
        Q,
        [
            "-80993/266500",
            "-63545625/272489444",
            "17917/25740",
            "14432/14625",
            "3276/2255",
            "1089759500/480464127",
        ],
    )
)


def square(x):
    return (
        x >= 0
        and isqrt(x.numerator * x.denominator) ** 2 == x.numerator * x.denominator
    )


def root(x):
    assert square(x)
    return Q(isqrt(x.numerator), isqrt(x.denominator))


if __name__ == "__main__":
    print(*A)
    print([root(1 + x * y) for x, y in choose(A, 2)])
    print([square(1 + x * x) for x in A])
    q = lcm(*(x.denominator for x in A))
    g = gcd(*(int(x * q) for x in A))
    print(q, g, [int(x * q / g) for x in A])
