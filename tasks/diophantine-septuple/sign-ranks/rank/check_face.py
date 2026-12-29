#!/usr/bin/env python3
"""Finite certificate for the face with factors 1081/119 and 289/23.

Requires Python 3.10+ and no other packages. Run without -O. This
file implements split two-descent, the common correction catalogue,
and the two residue calculations from face.tex. The final extension
to every depth in the base disk is proved in the text.
"""

from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd, isqrt, prod


R, S, U = Q(1081, 119), Q(289, 23), Q(799, 7)
D = Q(2737, 2)
B = (24829250329, 23974186896, 48803437225, 24851946025)
TRIPLES = [B[:i] + B[i+1:] for i in range(3)]


def square(x):
    return x >= 0 and isqrt(x.numerator*x.denominator)**2 == x.numerator*x.denominator


def val(n, q):
    assert isinstance(n, int) and n
    h = 0
    while n % q == 0:
        n //= q
        h += 1
    return h


def reduce_mod(x, m):
    return x.numerator * pow(x.denominator, -1, m) % m


def prime_factors(n):
    n = abs(n)
    assert n
    while n % 2 == 0:
        n //= 2
    d = 3
    while d*d <= n:
        if n % d == 0:
            yield d
        while n % d == 0:
            n //= d
        d += 2
    if n > 1:
        yield n


def bad_odd(b):
    return sorted({q for x, y in combinations(b, 2) for q in prime_factors(x-y)})


def bits(x, q):
    """Local squareclass. The real place is encoded by q = 0."""
    assert x
    if q == 0:
        return int(x < 0)
    x = x.numerator*x.denominator
    e = val(x, q)
    unit = x // q**e
    if q == 2:
        return 4*(e % 2) + {1: 0, 3: 1, 5: 2, 7: 3}[unit % 8]
    return 2*(e % 2) + int(pow(unit, (q-1)//2, q) != 1)


def dim(vectors):
    basis = {}
    for value in vectors:
        while value and value.bit_length() in basis:
            value ^= basis[value.bit_length()]
        if value:
            basis[value.bit_length()] = value
    return len(basis)


def candidates(b, q):
    for t in b:
        yield -t
    if q == 0:
        return
    bound = max(val(x-y, q) for x, y in combinations(b, 2))
    for k in range(-2, bound+4):
        for t in b:
            for a in range(1, 81):
                if a % q:
                    yield -t + a*Q(q)**k
                    yield -t - a*Q(q)**k


def differences(b, x):
    d = [x+t for t in b]
    if 0 in d:
        i = d.index(0)
        d[i] = prod(u for j, u in enumerate(d) if i != j)
    return d


def descent(b):
    support = [-1, 2] + bad_odd(b)
    columns = [(x, 1) for x in support] + [(1, x) for x in support]
    equations = []
    for q in [0] + support[1:]:
        width = 1 if q == 0 else 3 if q == 2 else 2

        def project(r, s):
            return bits(r, q) | (bits(s, q) << width)

        basis = []
        for x in candidates(b, q):
            r, s, t = differences(b, x)
            if bits(r*s*t, q):
                continue
            value = project(r, s)
            if dim(basis + [value]) == len(basis)+1:
                basis.append(value)
            if len(basis) == width:
                break
        # The local dimension is known. Enough independent witnesses
        # certify the exact image even though the search is finite.
        assert dim(basis) == width
        projected = [project(r, s) for r, s in columns]
        for j in range(1, 1 << (2*width)):
            if any((v & j).bit_count() % 2 for v in basis):
                continue
            equations.append(sum(
                ((j & v).bit_count() % 2) << k for k, v in enumerate(projected)
            ))
    return len(columns), dim(equations), len(columns)-dim(equations)-2


def correction(b, q, d):
    """Formula rk:mu on one cubic, given the three orders."""
    a, i, j = sorted(range(3), key=lambda k: d[k])
    u, h = d[a], d[i]
    if h == u:
        return Q(u)
    e = val(b[i]-b[j], q) - u
    assert 0 < h-u <= e
    return Q(h) - Q((h-u)**2, 2*e)


def projections(q, d):
    return tuple(
        correction(b, q, d[:i]+d[i+1:]) for i, b in enumerate(TRIPLES)
    )


def relative(v):
    return tuple(x-v[0] for x in v[1:])


def catalogue():
    data = {}
    for q in bad_odd(B):
        base = projections(q, [val(x, q) for x in B])
        options = {(Q(0), Q(0))}  # pole
        for i in range(4):
            distances = {j: val(B[i]-B[j], q) for j in range(4) if j != i}
            for h in range(0, max(distances.values())+3, 2):
                d = [min(h, distances.get(j, h)) for j in range(4)]
                if any(t % 2 for t in d):
                    continue
                options.add(relative(projections(q, d)))
        assert relative(base) in options
        data[q] = base, sorted(options)
    return data


def order(b, p):
    def symbol(x):
        t = pow(x, (p-1)//2, p)
        return -1 if t == p-1 else t

    return p+1+sum(symbol(prod(x+y for y in b)) for x in range(p))


def curve(b):
    a, c, d = b
    return sum(b), a*c+a*d+c*d, prod(b)


def ladder(E, t, n, modulus):
    """Normalized homogeneous multiples from (1,t)."""
    a, b, c = E
    cache = {0: (0, 1), 1: (1, t % modulus)}

    def rec(j):
        if j in cache:
            return cache[j]
        z, x = rec(j//2)
        if j % 2:
            Z, X = rec(j//2+1)
            u = (x*Z-z*X)**2
            v = 2*((x*X+b*z*Z)*(x*Z+z*X)+2*a*x*X*z*Z+2*c*z*z*Z*Z)-u*t
        else:
            u = 4*z*(x**3+a*x*x*z+b*x*z*z+c*z**3)
            v = (x*x-b*z*z)**2-4*c*z**3*(2*x+a*z)
        cache[j] = u % modulus, v % modulus
        return cache[j]

    return rec(n)


def division(E, x, n, modulus):
    """Independent check with classical division polynomials.

    Store psi_j for odd j, and psi_j/(2y) for even j.
    """
    a, b, c = E
    d, e, f, g = 4*a, 2*b, 4*c, 4*a*c-b*b
    w = 4*(x**3+a*x*x+b*x+c) % modulus
    polynomials = {
        0: 0, 1: 1, 2: 1,
        3: (3*x**4+d*x**3+3*e*x*x+3*f*x+g) % modulus,
        4: (2*x**6+d*x**5+5*e*x**4+10*f*x**3+10*g*x*x
            +(d*g-e*f)*x+e*g-f*f) % modulus,
    }

    def v(i):
        if i not in polynomials:
            j = i//2
            if i % 2 == 0:
                value = v(j)*(v(j+2)*v(j-1)**2-v(j-2)*v(j+1)**2)
            else:
                value = (v(j+2)*v(j)**3*(1 if j % 2 else w*w)
                         - v(j-1)*v(j+1)**3*(w*w if j % 2 else 1))
            polynomials[i] = value % modulus
        return polynomials[i]

    z = v(n)**2*(1 if n % 2 else w) % modulus
    t = (x*z-v(n-1)*v(n+1)*(w if n % 2 else 1)) % modulus
    return z, t


def direct_mu(b, q):
    """Diagnostic comparison of the formula with ten duplications."""
    r = min(b)
    a, d = [t-r for t in b if t != r]
    count = 0
    modulus = q**180
    for root in b:
        max_order = max(val(v-root, q) for v in b if v != root)
        for h in range(max_order+4):
            for unit in (1, 2, 3, 7, -1):
                t = -root+q**h*unit
                if any(t+s == 0 for s in b):
                    continue
                orders = [val(t+s, q) for s in b]
                if not all(x % 2 == 0 for x in orders):
                    continue
                expected = correction(b, q, orders)
                z, x = 1, (t+r) % modulus
                partial = Q(0)
                precision = modulus
                for j in range(1, 11):
                    zz = 4*z*x*(x+a*z)*(x+d*z) % precision
                    xx = (x*x-a*d*z*z)**2 % precision
                    assert xx or zz
                    eps = val(gcd(xx, zz), q)
                    scale = q**eps
                    z, x = zz//scale, xx//scale
                    precision //= scale
                    assert precision > q**20
                    partial += Q(eps, 4**j)
                assert 0 <= expected-partial <= Q(2*max_order+1, 4**10)
                count += 1
    return count


def residues(p):
    """Enumerate n modulo p^3 with all necessary square tests."""
    modulus = p**3
    offsets = [reduce_mod(x*x, modulus) for x in (Q(1), U, R, S)]
    squares = {x*x % p for x in range(p)}
    assert 2 not in squares and 0 not in [x % p for x in offsets]
    multiplier = reduce_mod(D**2, modulus)
    possible = set()
    for n in range(1, p):
        if not all(2*(n*n+y) % p in squares for y in offsets):
            continue
        for z in range(n, modulus, p):
            j = z*z % modulus
            t = multiplier*(j-1+offsets[1]*(pow(j, -1, modulus)-1)) % modulus
            if all(
                (t+v) % p in squares and (
                    (t+v) % p or (
                        (t+v) % (p*p) == 0 and (t+v)//(p*p) % p in squares
                    )
                ) for v in B
            ):
                possible.add(t)
    return possible


def log_residue(x, p):
    assert x % p
    return ((1-pow(x, p-1, p*p))//p) % p


def check():
    if not __debug__:
        raise RuntimeError("Run without Python optimization flags")
    assert R*S == U and all(square((1+x*x)/2) for x in (R, S, U))
    assert B == tuple(D**2*x for x in (
        (1+U)**2, (1-U)**2, 2*(1+U**2), 1+U**2+R**2+S**2
    ))
    assert all(square(x) for x in B)
    ranks = [descent(b) for b in TRIPLES]
    assert ranks == [(26, 23, 1), (24, 21, 1), (22, 19, 1)]
    print("descent", ranks)
    count = sum(direct_mu(b, q) for b in TRIPLES for q in bad_odd(b))
    assert count == 968
    print("direct correction controls", count)
    data = catalogue()
    assert {q: v for q, (v, _) in data.items() if any(v)} == {
        5: (1, 1, 0), 17: (1, 1, Q(4, 3)), 23: (1, 1, 1)
    }
    active = [q for q, (_, opts) in data.items() if len(opts) > 1]
    baseline = tuple(relative(data[q][0]) for q in active)
    choices = list(product(*(data[q][1] for q in active)))
    assert len(choices) == 768 and baseline in choices
    print("active prime counts", [(q, len(data[q][1])) for q in active])
    print("initial correction vectors", len(choices))
    expected = {
        29: ((40, 24, 32), (6, 23, 9), (4, 13, 19), 841, 29, 20),
        61: ((56, 64, 64), (1, 19, 49), (1, 32, 22), 3752, 92, 1),
    }
    for p in (29, 61):
        assert p not in data and all(v % p for v in B)
        assert all(
            t.denominator % p for base, opts in data.values()
            for vector in [base] + opts for t in vector
        )
        N = tuple(order(row, p) for row in TRIPLES)
        E = [curve(row) for row in TRIPLES]

        def local(t):
            values = []
            for model, n in zip(E, N):
                z, x = ladder(model, t, n, p**3)
                assert (z, x) == division(model, t, n, p**3)
                assert z % (p*p) == 0 and x % p and n % p
                values.append((
                    log_residue(x, p)*pow(n, -2, p) % p,
                    z//(p*p)*pow(x, -1, p) % p
                ))
            return values

        origin = local(0)
        W = tuple(w for _, w in origin)
        h = tuple(
            (a-sum(reduce_mod(base[j], p)*log_residue(q, p)
                   for q, (base, _) in data.items())) % p
            for j, (a, _) in enumerate(origin)
        )
        assert (N, W, h) == expected[p][:3]
        print("prime", p, "N", N, "W", W, "h", h)

        def profile(t):
            V = [(a-h[j]*w*pow(W[j], -1, p)) % p for j, (a, w) in enumerate(local(t))]
            return tuple((v-V[0]) % p for v in V[1:])

        def target(vector):
            return tuple(
                sum(reduce_mod(v[j], p)*log_residue(q, p)
                    for v, q in zip(vector, active)) % p for j in range(2)
            )

        images = {}
        search = residues(p)
        for t in search:
            images.setdefault(profile(t), set()).add(t)
        choices = [vector for vector in choices if target(vector) in images]
        assert baseline in choices
        result = len(search), len(images), len(choices)
        assert result == expected[p][3:]
        print("T residues, images, surviving vectors", result)
        if p == 29:
            assert {t % (p*p) for t in images[target(baseline)]} == {0}
            a, b = profile(p), profile(-p)
            derivatives = tuple((x-y)*pow(2, -1, p) % p for x, y in zip(a, b))
            assert derivatives == (27, 28)
            print("base vector forces T = 0 mod 29^2, derivatives", derivatives)
    assert choices == [baseline]
    print("Only the base correction vector remains.")


if __name__ == "__main__":
    check()
