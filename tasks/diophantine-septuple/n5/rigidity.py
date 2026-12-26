"""Six rigidity checks for Theorem 3a. Uses only Python's standard library.

The three stages are affine square-class reduction, split genus-two descent,
and a good-reduction tangent test. Every local spanning set is checked
against the full local dimension. A failure to span stops the computation.
"""

from functools import reduce
from operator import xor

from cover import bits, char, parameters, patterns, point, prime_set
from derive import Xor, laws, support, val
from input_row import Q, choose, gcd, lcm, prod, root, square

# T, d, first extension (index or zero), I, j, p, multiplier, tangent
CASES = (
    ("135", "2", None, "01235", 7, 17, 3, 13),
    ("135", "4", None, "02356", 7, 59, 16, 2),
    ("234", "1", "5", "01346", 7, 47, 40, 23),
    ("235", "1", "4", "01235", 6, 71, 24, 47),
    ("245", "1", "3", "01234", 7, 101, 24, 24),
    ("345", "1", "2", "03456", 7, 53, 12, 12),
)


def reference(T, d, x):
    """The two parameters above the same midpoint. Check the involution."""
    R, S = parameters(T, d)
    A = tuple(map(point, T))
    d = point(d)
    y = Q(-171988, 263835)
    pairs = [u * v for u, v in choose(A, 2)]
    s, h, k = sum(A), sum(pairs), prod(A)
    n = 1 + sum(u * v for u, v in choose([root(1 + r) for r in pairs], 2))

    def uvw(m):
        return (
            (m - n) ** 2,
            2 * (m * n * (m + n + 2 * h) + k * s * (m + n) + 2 * k * k),
            (m * n - k * s) ** 2 - 4 * k * k * (m + n + h),
        )

    def g(m):
        u, v, w = uvw(m)
        return k * k * u + k * d * v + d * d * w

    a = k + d * n
    c = g(0)
    b = g(1) - c - a * a
    z0 = b / (2 * a)
    scale = (a * pairs[0] + root(g(-pairs[0])) - z0) / R[1]
    assert scale > 0

    def f(m):
        u, _, w = uvw(m)
        return w - k * k * x * y * u

    A2 = n * n - k * k * x * y
    C = f(0)
    B = f(1) - C - A2
    roots = [(-B + sign * root(B * B - 4 * A2 * C)) / (2 * A2) for sign in (1, -1)]
    (m,) = [z for z in roots if uvw(z)[1] == k * (x + y) * uvw(z)[0]]
    assert m != n and f(m) == 0
    ts = [(eps * root(g(m)) - a * m - z0) / scale for eps in (1, -1)]
    K = (z0 * z0 - c) / scale**2
    assert ts[0] * ts[1] == K and K and R[0] == 0
    assert all(R[i] * R[i + 1] == K for i in (1, 3, 5))
    for t in ts:
        assert all(t - r for r in R) and all(
            square(q * prod(t - R[i] for i in L)) for q, L in S
        )
        assert (c - (z0 + scale * t) ** 2) / (2 * a * scale * t) == m
    assert any(not square((ts[0] - r) / (ts[1] - r)) for r in R)
    return R, S, ts


def affine(R, S, ts, known):
    """Take the affine hull of each local set in the proof of Theorem 3."""
    H = [-1] + support(R, S, known)
    n = len(H)
    M = Xor()
    for p in H + [q for q in known if q not in H and q < 100]:
        b = bits(p)
        forms = [
            sum((char(q, p) >> k & 1) << (n * i + j + 1) for j, q in enumerate(H))
            for i in range(7)
            for k in range(b)
        ]
        targets = [(char(c, p), L) for c, L in S]
        cand = {
            sum(v << (i * b) for i, v in enumerate(C))
            for C in patterns(R, p)
            if all(reduce(xor, (C[i] for i in L)) == a for a, L in targets)
        }
        for t in ts:
            assert sum(char(t - r, p) << (i * b) for i, r in enumerate(R)) in cand
        for m, c in laws(cand, b):
            M.add(reduce(xor, (f for i, f in enumerate(forms) if m >> i & 1), c))
    assert 0 not in M.bb and len(M.bb) == 7 * n - 1
    return 7 * n


def factors(x, known):
    x = abs(x)
    assert x
    for p in known:
        if x == 1:
            break
        if x % p == 0:
            e = val(x, p)
            x //= p**e
            yield p, e
    assert x == 1, x


def monic(labels, known):
    """X = prod(t_i) g u / (denominator * L^2) after clearing the labels."""
    den = lcm(*(x.denominator for x in labels))
    t = [int(x * den) for x in labels]
    g = gcd(*t)
    t = [i // g for i in t]
    assert all(t) and len(set(t)) == 5
    P = prod(t)
    roots = [-P // v for v in t]
    L = prod(p ** (e // 2) for p, e in factors(gcd(*roots), known))
    W = [v // (L * L) for v in roots]
    scale = Q(P * g, den * L * L)
    assert all(-scale / r == v for r, v in zip(W, labels))
    assert prod(-v for v in W) * L**10 == P**4
    H = sorted({2} | {p for x, y in choose(W, 2) for p, _ in factors(x - y, known)})
    return W, H


def local_basis(W, p):
    """Use torsion, the base point and a short list of trial abscissae."""
    target = 2 if p < 0 else 6 if p == 2 else 4
    table = Xor()

    def trials():
        yield from W
        yield 0
        if p > 0:
            depths = sorted(
                {0, 1, 2}
                | {val(x - y, p) + k for x, y in choose(W, 2) for k in (0, 1, 2)}
            )
            for i in range(1, 151):
                for e in depths:
                    for w in W:
                        for sign in (-1, 1):
                            yield w + sign * i * p**e

    for x in trials():
        vals = [x - r for r in W]
        if 0 in vals:
            vals[vals.index(0)] = prod(t for t in vals if t)
        elif char(prod(vals), p):
            continue
        assert reduce(xor, (char(v, p) for v in vals)) == 0
        table.add(sum(char(v, p) << (i * bits(p)) for i, v in enumerate(vals[:4])))
        if len(table.bb) == target:
            return table.bb
    raise AssertionError(("incomplete local image", p, len(table.bb)))


def descent(W, H):
    """Intersect the full local images in the first four global coordinates."""
    U = [-1] + H
    M = Xor()
    for p in U:
        basis = sorted(local_basis(W, p).items(), reverse=True)

        def normal(v, basis=basis):
            for i, w in basis:
                if v >> i & 1:
                    v ^= w
            return v

        cols = [normal(char(q, p) << (i * bits(p))) for i in range(4) for q in U]
        for j in range(4 * bits(p)):
            M.add(sum(((v >> j) & 1) << i for i, v in enumerate(cols)))
    assert 4 * len(U) - len(M.bb) == 5
    return len(H)


def mod(v, q):
    return v.numerator * pow(v.denominator, -1, q) % q


def residue(labels, p):
    L = [mod(v, p) for v in labels]
    assert len(set(L)) == len(L) == 7 and all(L)
    sq = {i**2 % p for i in range(p)}
    assert not all(v * L[0] % p in sq for v in L)
    assert [i for i in range(p) if all((1 + i * z) % p in sq for z in L)] == [0]


def tangent(labels, p, m):
    """Compute m[(0,1)-infinity] modulo p^2 in quadratic Mumford charts."""
    q = p * p
    L = [mod(v, q) for v in labels]
    f = [1]
    for v in L:
        f = [(a + v * b) % q for a, b in zip(f + [0], [0] + f)]
    e = pow(f[5], -1, q)
    # Start with 2P. The chart is u=x^2+b*x+a, v=c+d*x.
    a, b, c, d = 0, 0, 1, f[1] * pow(2, -1, q) % q
    for j in range(2, m):
        # The interpolating polynomial is 1+s*x+r*x^2.
        if j == 2:
            r = (f[2] - d * d) * pow(2, -1, q) % q
        else:
            r = (1 - c) * pow(a, -1, q) % q
        s = (d + r * b) % q
        B = ((f[4] - r * r) * e - b) % q
        A = ((f[3] - 2 * r * s) * e - B * b - a) % q
        assert (f[1] - 2 * s - f[5] * a * A) % q == 0
        assert (f[2] - s * s - 2 * r - f[5] * (b * A + B * a)) % q == 0
        a, b, c, d = A, B, (r * A - 1) % q, (r * B - s) % q
    assert c % p == d % p == 0
    roots = []
    h = 0
    for z in L:
        x = -pow(z, -1, p) % p
        if (x * x + b * x + a) % p == 0:
            roots.append(x)
            fp = sum(i * v * x ** (i - 1) for i, v in enumerate(f) if i)
            h += x * ((c + d * x) // p) * pow(fp, -1, p)
    assert len(set(roots)) == 2 and h % p
    return sorted(roots), h % p


def main():
    known = sorted(prime_set())
    for T, d, x, I, j, p, m, h in CASES:
        R, S, ts = reference(T, d, point(x) if x else Q(0))
        size = affine(R, S, ts, known)
        b = [1 / (ts[0] - r) for r in R] + [Q(0)]
        assert p in known and p > 3
        residue(b[:7], p)
        L = [b[int(i)] - b[j] for i in I]
        count = descent(*monic(L, known))
        roots, h0 = tangent(L, p, m)
        assert h0 == h != 0
        print(T, d, size, count, I, j, p, m, *roots, h)
    print(
        "Six one-dimensional affine systems, six rank-one Jacobians, six unique pairs."
    )


if __name__ == "__main__":
    main()
