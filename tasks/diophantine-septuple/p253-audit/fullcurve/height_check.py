#!/usr/bin/env python3
"""Independent first-order check at 47 for S3892. Input: specialized Flynn forms.

python3 height_check.py ../special.json

Only the B forms are read. The height corrections are tested with fixed-length intervals.
The Jacobian calculation uses consecutive addition, and the elliptic
calculation uses division polynomials and the exact chord law.
"""
import json
import sys
from fractions import Fraction as Q
from math import prod, isqrt, gcd, lcm
from itertools import combinations

from directions import tangent, times
from pade import norm_direction

if not __debug__:
    raise SystemExit("Enable assertions (no -O).")

p = 47
a, b = 3517, -128 * 3645
G, P = (-3456, 48384), (-1440, 70560)
U, V, L = -37440, 43680, 641641029120
T = tuple(map(Q, ("-7/6", "-15/14", "-624/847", "1680/3481", "16/21", "910/1083")))
B = T[:2] + T[3:]
roots = (0, 3328, -127946, -94770, -89424)
corrections = [
    {2: 7, 3: 2, 5: Q(1, 2), 7: Q(4, 3), 13: Q(3, 2)},
    {2: 7, 3: 4, 5: Q(1, 2), 13: Q(3, 2)},
    {2: 8, 3: 4, 7: Q(4, 3)},
    {2: 2, 3: 4, 7: Q(4, 3), 13: 2},
    {2: Q(7, 2), 3: Q(5, 3), 5: Q(1, 2), 7: Q(4, 3)},
    {2: Q(7, 2), 3: Q(9, 4), 7: Q(5, 6)},
]


def red(t, m=p):
    return t.numerator * pow(t.denominator, -1, m) % m


def jlog(s):
    # Recenter at x=s and put v=y/y(s). Compute the first term of 216 D_s.
    c2 = prod(1 + t * s for t in B)
    c = Q(isqrt(c2.numerator), isqrt(c2.denominator))
    assert c * c == c2 and red(c)
    f = [1]
    for t in B:
        f = times(f, [1, red(t / (1 + s * t), p * p)])
    f = [x % (p * p) for x in f]
    n = 216
    (r, t), _, _ = tangent(f, p, n)
    assert (r, t) == norm_direction(f, p, n)[0]
    return red(r / (c * n)), red((s * r + t) / (c * n))


def plus(X, Y):
    if X is None or Y is None:
        return X or Y
    x, y = X
    u, v = Y
    if u == x and v == -y:
        return None
    h = Q(3 * x*x + 2 * a*x + b, 2*y) if u == x else Q(v-y, u-x)
    z = h*h - a - x - u
    return z, h*(x-z)-y


def check_elliptic():
    for t, y in (P, G):
        assert y*y == t**3 + a*t*t + b*t
    A = P
    for _ in range(5):
        assert A is not None
        A = plus(A, P)
    assert A is None
    Z = G
    for digit in bin(24)[3:]:
        Z = plus(Z, Z)
        if digit == '1':
            Z = plus(Z, G)
    t = -Z[0] / Z[1]
    assert red(t) == 0
    return red(2 * t / (24 * p))  # dX/Y=2 dt+... at infinity.


def ell_numerators(X0, Y0, n):
    """Integer division polynomials evaluated at the indicated point."""
    X, Y = X0, Y0
    psi = [0, 1, 2*Y, 3*X**4 + 4*a*X**3 + 6*b*X**2 - b*b,
           4*Y*(X**6 + 2*a*X**5 + 5*b*X**4 - 5*b*b*X**2 - 2*a*b*b*X - b**3)]
    for k in range(5, n+2):
        j = k // 2
        if k % 2:
            psi.append(psi[j+2]*psi[j]**3 - psi[j-1]*psi[j+1]**3)
        else:
            c = psi[j]*(psi[j+2]*psi[j-1]**2 - psi[j-2]*psi[j+1]**2)
            assert c % (2*Y) == 0
            psi.append(c // (2*Y))
    assert psi[n] % p == 0
    return X * psi[n]**2 - psi[n-1] * psi[n+1]


class Dual:
    """Truncated polynomials a + b epsilon over F_47."""
    def __init__(self, value, slope=0):
        self.x, self.d = value % p, slope % p

    def __add__(self, z):
        if isinstance(z, int):
            z = Dual(z)
        return Dual(self.x + z.x, self.d + z.d)

    __radd__ = __add__

    def __mul__(self, z):
        if isinstance(z, int):
            z = Dual(z)
        return Dual(self.x*z.x, self.d*z.x + self.x*z.d)

    __rmul__ = __mul__

    def __sub__(self, z):
        return self + (-1)*z

    def __pow__(self, n):
        if n == 0:
            return Dual(1)
        if n == -1:
            h = pow(self.x, -1, p)
            return Dual(h, -self.d*h*h)
        return Dual(pow(self.x, n, p), n*pow(self.x, n-1, p)*self.d)

    def logarithmic(self):
        return self.d * pow(self.x, -1, p) % p


def local_elliptic():
    # At a point of order six, phi_6 = X*psi_6^2 - psi_5*psi_7
    # has the same first jet as -psi_5*psi_7.
    X = Dual(P[0], 1680)
    Y2 = X**3 + a*X**2 + b*X
    C = X**6 + 2*a*X**5 + 5*b*X**4 - 5*b*b*X**2 - 2*a*b*b*X - b**3
    d3 = 3*X**4 + 4*a*X**3 + 6*b*X**2 - b*b
    d5 = 32 * Y2**2 * C - d3**3
    d7 = d5*d3**3 - 128 * Y2**2 * C**3
    phi6 = (-1)*d5*d7
    assert phi6.x == ell_numerators(*P, 6) % p
    return phi6.logarithmic() * pow(6, -2, p) % p


def repeated(forms, initial, n, jets=False):
    """Solve B(a_j,a_1)=a_(j+1) odot a_(j-1), in consecutive order."""
    m = p*p
    reduce = (lambda x: x) if jets else (lambda x: x % m)
    inverse = (lambda x: x**-1) if jets else (lambda x: pow(x, -1, m))
    unit = (lambda x: x.x != 0) if jets else (lambda x: x % p != 0)
    zero = (lambda x: (x.x, x.d) == (0, 0)) if jets else (lambda x: x % m == 0)
    previous = [Dual(0), Dual(0), Dual(0), Dual(1)] if jets else [0, 0, 0, 1]
    current = list(initial)
    for j in range(1, n):
        i = next(k for k in range(4) if unit(previous[k]))
        z = current + list(initial)
        powers = [(1, x, x*x) for x in z]
        def eval_form(a, b):
            terms = forms[str(min(a, b)) + str(max(a, b))]
            return reduce(sum(c*prod(powers[h][e] for h, e in powerset) for c, powerset in terms))
        h = inverse(previous[i])
        top = eval_form(i, i) * h
        nxt = [reduce((2*eval_form(i, r) - top*previous[r])*h) for r in range(4)]
        assert all(zero(2*eval_form(r, r) - 2*nxt[r]*previous[r]) for r in range(4))
        previous, current = current, nxt
        assert j + 1 == n or any(unit(x) for x in current[:3])
    assert all(zero(x) for x in current[:3]) and unit(current[-1])
    return current[-1]


def scaled_log(x):
    assert x % p
    return (1 - pow(x, p-1, p*p)) // p % p


def primitive(z):
    den = lcm(*(c.denominator for c in z))
    v = [int(c * den) for c in z]
    assert gcd(*v) == 1
    return v


def jacobian_lifts():
    w = U + V*T[2]
    z2 = prod(w-t for t in roots)
    z = Q(isqrt(z2.numerator), isqrt(z2.denominator))
    assert z*z == z2
    f = [1]
    for r in roots:
        f = times(f, [-r, 1])
    s, t = U+w, U*w
    A = sum(2*f[2*i]*t**i + f[2*i+1]*t**i*s for i in range(3))
    return [[0, 1, U, U*U], primitive([0, 1, w, w*w])] + [
        primitive([1, s, t, (A - sign*2*L*z) / (U-w)**2]) for sign in [1, -1]]


def check_corrections(forms, points):
    # Recover delta on the Kummer locus from B(a,a)=delta(a) odot e.
    def duplicate(z):
        if len(z) == 2:
            h, x = z
            return [4*h*x*(x*x + a*x*h + b*h*h), (x*x - b*h*h)**2]
        return [(2 if i < 3 else 1) * sum(
            c*prod(z[j % 4]**e for j, e in powers) for c, powers in forms[str(i)+"3"])
            for i in range(4)]

    def valuation(n, ell):
        assert n
        k = 0
        while n % ell == 0:
            n //= ell
            k += 1
        return k

    for z, mu in zip(points, corrections):
        rr = roots if len(z) == 4 else (0, 128, -3645)
        disc = (256 if len(z) == 4 else 16) * prod((r-t)**2 for r, t in combinations(rr, 2))
        left = gcd(*duplicate(z))
        for ell, expected in mu.items():
            assert left % ell == 0
            left //= ell**valuation(left, ell)
            d = valuation(disc, ell)
            bound = max(2, d*d//3 if len(z) == 4 else d)
            assert expected.denominator <= bound
            # Fixed 18 steps, independent of the primary run's stopping point.
            steps = 18
            modulus, y = ell**(steps*d+1), z
            lower = Q(0)
            for k in range(1, steps+1):
                y = [u % modulus for u in duplicate(y)]
                e = valuation(gcd(modulus, *y), ell)
                assert e <= d
                y = [u // (ell**e) for u in y]
                modulus //= ell**e
                lower += Q(e, 4**k)
            tail = Q(d, 3 * 4**steps)
            assert tail * bound**2 < 1 and lower <= expected <= lower + tail
        assert left == 1  # Other primes have epsilon=0 at the first step.


def check_depth_conditions():
    """Only implications of the input depths, independent of how they are obtained."""
    support = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 59, 103)
    residual = abs(V*L*1680*P[1])
    for rr in (roots, (0, 128, -3645)):
        residual *= prod(abs(u-v) for u, v in combinations(rr, 2))

    def valuation(t, ell):
        a, b = t.numerator, t.denominator
        assert a
        d = 0
        while a % ell == 0:
            a //= ell
            d += 1
        while b % ell == 0:
            b //= ell
            d -= 1
        return d

    borderline = []
    for ell in support:
        e = valuation(residual, ell)
        assert e > 0
        residual //= ell**e
        depth = {2: 9, 3: 7, 5: 4, 7: 5}.get(ell, 2)
        least = depth + min(valuation(t, ell) for t in B)
        assert least >= (3 if ell == 2 else 0)
        if least == 0:
            borderline.append(ell)
        assert depth + valuation(V, ell) > valuation(2*L, ell)
        assert depth + valuation(1680, ell) > valuation(2*P[1], ell)
    assert residual == 1 and borderline == [19, 59]
    print("depth implications: support", len(support), "borderline", borderline)


def main():
    raw = json.load(open(sys.argv[1]))["B"]
    forms = {key: [(v, [(j, int(e)) for j, e in enumerate(k) if int(e)])
                   for k, v in terms.items()] for key, terms in raw.items()}
    assert tuple(U - V/t for t in B) == roots
    assert prod(U-z for z in roots) == L*L
    assert tuple(P[0] - 1680/T[i] for i in [0, 1, 4]) == (0, 128, -3645)
    check_depth_conditions()
    gl = check_elliptic()
    logs = jlog(Q(0)), jlog(T[2])
    (a0, b0), (a1, b1) = logs
    inv = pow(a0*b1 - a1*b0, -1, p)
    r, s = b1*inv % p, -b0*inv % p
    assert gl
    W = Dual(U, V)
    derivative = repeated(forms, [Dual(0), Dual(1), W, W**2], 216, True)
    jl = derivative.logarithmic() * pow(216, -2, p) % p
    el = local_elliptic()
    # Primitive lifts in order D0, D1, D0+D1, D0-D1. Orders are checked.
    points = jacobian_lifts()
    check_corrections(forms, points + [[1, P[0]], [1, G[0]]])
    ns = [216, 216, 54, 12, 6, 24]
    nums = [repeated(forms, z, n) for z, n in zip(points, ns)]
    nums += [ell_numerators(*P, 6), ell_numerators(*G, 24)]
    H = [(pow(n, -2, p)*scaled_log(v)
          - sum(red(t)*scaled_log(q) for q, t in corr.items())) % p
         for n, v, corr in zip(ns, nums, corrections)]
    h0, h1, hp, hm, he, hg = H
    assert he == 0 and (hp + hm - 2*h0 - 2*h1) % p == 0
    global_j = (2*r*h0 + s*(hp - h0 - h1)) % p
    difference = (global_j - jl + 2*el) % p
    print("S3892 p=47 ord(P)=6 logs", logs, gl, "inverse column", (r, s))
    print("heights after verifying corrections", H, "multipliers", ns)
    print("global J", global_j, "global E", 0, "local J", jl, "local E", el,
          "local J-2E", (jl-2*el) % p, "difference", difference)
    assert (logs, gl, r, s) == (((5, 15), (24, 3)), 44, 38, 45)
    assert H == [24, 31, 38, 25, 0, 17]
    assert (global_j, jl, el, difference) == (25, 12, 21, 8)


if __name__ == "__main__":
    main()
