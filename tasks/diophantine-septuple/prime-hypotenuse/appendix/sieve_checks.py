"""Finite checks for Appendix G. No assertion about a limiting prime count."""
from fractions import Fraction as F
from math import factorial, isqrt

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def exp_bounds(x, n=32):
    """Truncate the positive series and majorize its tail geometrically."""
    assert 0 < x < n
    lower = sum(x**j / factorial(j) for j in range(n+1))
    upper = lower + (x**(n+1) / factorial(n+1)) / (1 - x/(n+2))
    return lower, upper


def constants():
    # 5 log(2) < 7/2 and log(175) < 517/100.
    assert exp_bounds(F(7, 10))[0] > 2
    assert exp_bounds(F(517, 100))[0] > 175
    t = F(7, 2)
    loss = exp_bounds(t)[1] * t**14 / factorial(14) / (1 - t*t/(15*16))
    assert loss < F(17, 1000)
    cost = 14 * 2 + 2 * 2  # sum (14+2j) 2^(-j)
    z, y, level = F(1, 1250), F(7, 50), F(83, 500)
    assert cost*z + y == F(207, 1250) < level < F(1, 6)
    assert y/z == 175
    mean = 4/y + 5 * (F(517, 100) - 1 + z/y) / (1 - F(17, 1000))
    assert mean < F(499, 10)
    # The four power-saving estimates after multiplication by R^(-1+1/1000).
    powers = [(F(2, 3), 3), (F(1, 3), 4), (F(5, 6), 2), (F(1, 2), 4)]
    largest = max(a + (b-1+F(1, 1000))*level for a, b in powers)
    assert largest < 1 and -1+F(1, 1000) < 0
    print("Bonferroni loss upper constant", float(loss), "(rounded)")
    print("Weighted mean upper constant", float(mean), "(rounded)")
    print("Largest power away from the term X/R^(999/1000):", largest)


def directions(limit=5000):
    count = 0
    for p in range(7, limit+1, 2):
        if any(p % j == 0 for j in range(3, isqrt(p)+1, 2)):
            continue
        units = first = second = 0
        # The last representative is the point at infinity.
        for t in range(p+1):
            m, n = (1, 0) if t == p else (t, 1)
            u, v = (m*m-n*n) % p, (2*m*n) % p
            leg = u*v % p == 0
            split = p % 8 == 1 and (u*u-v*v) % p == 0
            assert not (leg and split)
            if (m*m+n*n) % p == 0:
                assert not leg and not split
                continue
            units += 1
            first += leg
            second += split
        assert units == p - (1 if p % 4 == 1 else -1)
        assert first == 4 and second == 4*(p % 8 == 1)
        assert first + second < units
        count += 1
    print("Local direction counts checked at", count, "primes from 7 to", limit)


if __name__ == "__main__":
    constants()
    directions()
