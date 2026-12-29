"""Exact integer/rational certificates for the rate at t = 167/250.

The trial vector is data. The check is independent of the search algorithm.
"""

from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path


def lower(z, p, b2):
    # Fixed theta in (18), in an orthonormal basis with first vector A_0.
    theta = Q(37, 2500)
    a, b = (1 - theta) ** 2, theta * (1 - theta) / z
    m = b * (1 - p * p)
    det = a * m
    # Compare B_*^2 det (a+b+2 sqrt(det)) and c^2(m+sqrt(det))^2.
    c = Q(720879, 1000000)
    x = b2 * det * (a + b) - c * c * (m * m + det)
    y = 2 * (b2 * det - c * c * m)

    def positive(u, v):
        if v == 0:
            return u > 0
        if v > 0:
            return u >= 0 or v * v * det > u * u
        return u > 0 and u * u > v * v * det

    assert positive(x, y)
    print("PASS lower rate at theta = 37/2500 exceeds 0.720879")


def certificate():
    t = Q(167, 250)
    z = (1 - t) / (1 + t)
    p = 1 - z
    b2 = 4 * z * (t * t / (1 - t * t)) ** 2
    assert z == Q(83, 417) and p == Q(334, 417)
    lower(z, p, b2)
    r = 384
    w = list(map(int, Path(__file__).with_name("u384.txt").read_text().splitlines()))
    assert len(w) == r + 1 and w[0] == 1 << 800
    # Exact squared norm g via the triangular change of basis.
    pp = [(-334) ** h for h in range(r + 1)]
    pw = [417**j for j in range(r + 1)]
    b = [comb(r, j) for j in range(r + 1)]
    gram = 417**2 - 334**2
    num = 0
    for h in range(r + 1):
        a = sum(comb(h, j) * pp[h - j] * pw[j] * w[j] for j in range(h + 1))
        num = gram * num + b[h] * a * a
    g = Q(num, gram**r * w[0] ** 2)
    assert 209 < g < 210
    # Multiply the probability polynomial by (theta+(1-theta))^r.
    # Work with one denominator for all coefficients in Bernstein degree 3r.
    base = [b[j] * pw[j] * 83 ** (r - j) * w[j] ** 2 for j in range(r + 1)]
    den = 83**r * w[0] ** 2
    coeffs = [0] * (3 * r + 1)
    for j, c in enumerate(base):
        for i, k in enumerate(b):
            coeffs[i + j] += c * k
    assert coeffs[0] == den
    upper = Q(726124, 1000000)
    threshold = upper ** (2 * r) * den / (b2**r * g)
    best_n, best_d, index = 0, 1, -1
    for k, c in enumerate(coeffs):
        d = comb(3 * r, k)
        assert c * threshold.denominator < d * threshold.numerator
        if c * best_d > best_n * d:
            best_n, best_d, index = c, d, k
    assert index == 28
    assert Q(9437, 1000) < Q(best_n, best_d * den) < Q(9438, 1000)
    assert upper < sum(Q(-8, 25) ** j / factorial(j) for j in range(8))
    print("PASS transition upper bound < 0.726124 < exp(-0.32)")
    print(f"PASS {len(coeffs)} exact Bernstein coefficients, maximum index {index}")


if __name__ == "__main__":
    certificate()
