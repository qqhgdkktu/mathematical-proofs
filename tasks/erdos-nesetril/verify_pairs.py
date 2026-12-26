"""Replay the pair inequalities using only integers and fractions (Python 3).

Run from any directory. See proof.md for the row conventions. No LP solver,
matrix from the search or recorded list of cases is used by this checker.
"""
import json
from fractions import Fraction
from math import ceil, comb, floor
from pathlib import Path

PALETTES = (68, 90, 115, 142, 173, 207, 244, 284, 326)


def cases(d, k):
    D = 2*d*(d-1)
    C = D-k
    A = 3*k//2 - Fraction(1, 3) - D
    B = Fraction(d*d, 2) + 2*d - 1
    T = 2 + Fraction(2*(k % 2), D)
    if not (0 < A < B and 0 <= C and C//d >= 2):
        raise ValueError("outside the hypotheses")
    end = (B*(B+C) - T*A*(A+C))/(B-A)
    for n in range(floor(T*A)+1, ceil(end)):
        cap = ceil((A+C)*(n-T*A))-1
        for m in range((2*n+d-1)//d, 2*n+1):
            yield n, m, cap


def pair_types(d, C):
    # Keep both tie orders. a, b count common neighbors reached by a
    # red edge at the first and second endpoint respectively.
    for r in range(1, d+1):
        for s in range(r, d+1):
            for j, k in ((0, 0), (1, 0), (1, 1)):
                for p in range(r-k+1):
                    for t in range(s-k+1):
                        if j == 0 and p and t:
                            if max(p, t) >= d or p*t-min(p, t) > C:
                                continue
                        a, b = r-k-p, s-k-t
                        limit = min(a+b, d-j-max(p, t), C//d if k else d)
                        for c in range(max(a, b), limit+1):
                            yield r, s, j, k, a, b, a+b-c, c


def charge(d, C, j, a, c):
    """Doubled charge at the first endpoint, including the triangle discount."""
    return a*(2*(c-1) + (2*d+1-C//d)*j)


def integer(x, low=None, high=None):
    if type(x) is not int or (low is not None and x < low) or (high is not None and x > high):
        raise ValueError(f"invalid certificate entry {x!r}")
    return x


def coefficients(d, C, cert):
    """Return one lower bound per pair and the vertex coefficients."""
    degrees = range(1, d+1)
    mu = integer(cert["rate"], 0)
    rows = cert["rows"]
    if integer(cert["d"]) != d or len(rows) != d:
        raise ValueError("bad degree or row count")
    step = {}
    for r, row in enumerate(rows, 1):
        red, blue, a, b, z, common, mass, count, cost, excess, *cover = row
        for x in row:
            integer(x)
        if min(blue, a, common, cost, *cover) < 0 or len(cover) != (r+1)//2:
            raise ValueError("bad price or cover range")
        for i in range(r+1):
            step[r, i] = sum(v*((i <= h)-(i >= r-h)) for h, v in enumerate(cover))

    # Integer supporting lines for the two-step counts.
    slope = {(r, s): 0 for r in degrees for s in degrees}
    weight = slope.copy()
    offset = {s: 0 for s in degrees}
    for r, s, h, v in cert["paths"]:
        integer(r, 1, d)
        integer(s, 1, d)
        integer(h, 1, s-1)
        integer(v, 0)
        slope[r, s] += h*v
        weight[r, s] += v
        offset[s] += comb(h+1, 2)*v
    wedge = {r: max(weight[r, s] for s in degrees) for r in degrees}

    def vertex(r, n, m):
        red, blue, a, b, z, common, mass, count, cost, excess = rows[r-1][:10]
        overflow = max(0, 2*cost + max(0, excess) - mu)
        return (-r*red + (r-d)*blue - r*(d-1)*a + r*(b+z) - d*(d-1)*common
                + (r-2*n)*mass + (1-m)*count - r*(n-1)*excess
                - r*C*overflow - offset[r])

    def side(r, s, j, k, a, b, z, c):
        red, blue, first, second, both, common, mass, count, cost, excess = rows[r-1][:10]
        return (red*k + blue*(j-k) + first*a + second*(b-j*s) + both*(z-k*s)
                + common*c + mass*s + count + cost*charge(d, C, j, a, c)
                + excess*s*(r*j-k+a) + (1-j)*(s-b)*step[r, a] + k*slope[r, s])

    def pair(r, s, j, k, a, b, z, c):
        return (side(r, s, j, k, a, b, z, c) + side(s, r, j, k, b, a, z, c)
                - (wedge[r]*z if r == s else 0))

    least = min(pair(*args) for args in pair_types(d, C))
    return mu, least, vertex


def excludes(coeff, d, n, m, cap):
    mu, least, vertex = coeff
    needed = 2*mu*cap - comb(m, 2)*least
    values = [vertex(r, n, m) for r in range(1, d+1)]
    # The vertex multiplicities sum to m, their degree sum is 2n.
    return (m*min(values) > needed or
            all(2*n*v > r*needed for r, v in enumerate(values, 1)))


def verify(path):
    data = [json.loads(line) for line in path.read_text(encoding="ascii").splitlines()]
    for cert in data:
        integer(cert["d"], 7, 15)
    for d, k in enumerate(PALETTES, 7):
        coeffs = [coefficients(d, 2*d*(d-1)-k, c) for c in data if c["d"] == d]
        checks = list(cases(d, k))
        for n, m, cap in checks:
            if not any(excludes(c, d, n, m, cap) for c in coeffs):
                raise ArithmeticError(f"uncovered d={d} k={k} n={n} m={m}")
        print(f"d={d} k={k} n={checks[0][0]}..{checks[-1][0]} "
              f"cases={len(checks)} certificates={len(coeffs)}")


if __name__ == "__main__":
    verify(Path(__file__).with_name("certificates.jsonl"))
