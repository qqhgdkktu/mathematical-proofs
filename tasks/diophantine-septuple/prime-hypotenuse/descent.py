"""Full split 2-descent for a Pythagorean triple. Standard Python >= 3.10."""

from functools import lru_cache
from math import gcd, prod

if not __debug__:
    raise RuntimeError("Run without -O")


@lru_cache(maxsize=30000)
def factors(n):
    n = abs(n)
    assert n
    result = []
    p = 2
    while p * p <= n:
        if n % p == 0:
            result.append(p)
            while n % p == 0:
                n //= p
        p = 3 if p == 2 else p + 2
    if n > 1:
        result.append(n)
    return tuple(result)


def val(a, p):
    assert a
    v = 0
    while a % p == 0:
        a //= p
        v += 1
    return v


def at2(x):
    """Low bit is valuation parity, higher bits give the odd unit modulo 8."""
    v = val(x, 2)
    return (v & 1) | {1: 0, 3: 6, 5: 4, 7: 2}[(x >> v) % 8]


def two_image(roots, trace=False):
    """Span actual local images until all eight classes are present.

    An unsuccessful search raises an exception. It never gives a smaller bound.
    A pair (x,s) represents x/2**s. A root is evaluated using its two differences.
    """

    def trials():
        yield from ((x, 0) for x in roots)
        for d in range(
            -2, 4 + max(val(x - y, 2) for x in roots for y in roots if x != y)
        ):
            for r in roots:
                for t in (1, 3, 5, 7):
                    yield r * (1 << max(0, -d)) + t * (1 << max(0, d)), max(0, -d)

    S = {0}
    witness = []
    for x, s in trials():
        vals = [x - (r << s) for r in roots]
        if 0 in vals:
            vals[vals.index(0)] = prod(t for t in vals if t)
            if s % 2:
                continue  # root already tested with s=0
        a, b, c = [at2(t) ^ (s & 1) for t in vals]
        if a ^ b ^ c:
            continue
        g = a | (b << 3)
        if g not in S:
            witness.append(((x, s), g, vals))
            S |= {g ^ h for h in S}
            if len(S) == 8:
                if trace:
                    print(witness)
                return S
    raise ArithmeticError(roots)


def rank(rows):
    pivots = {}
    for v in rows:
        while v:
            i = v.bit_length()
            if i not in pivots:
                pivots[i] = v
                break
            v ^= pivots[i]
    return len(pivots)


def bits(col):
    return sum(int(bool(x)) << i for i, x in enumerate(col))


def equations(roots, basis, flips=(), trace=False):
    """Rows over F_2 in two blocks for a and b. The third class is ab.

    Optional ordered pairs in flips reverse the specified Legendre symbols
    for the second character table in the seven-prime calculation only.
    """
    assert roots[0] == 0 and len(set(roots)) == 3
    k = len(basis)

    def coord(v):
        return v, v << k, v ^ (v << k)

    # At infinity the coordinate of the least root must be positive.
    sign = coord(1)
    yield sign[roots.index(min(roots))]
    img = two_image(roots, trace)
    units = [at2(x) for x in basis]
    cols = units + [v << 3 for v in units]
    for mask in range(1, 64):
        if all((t & mask).bit_count() % 2 == 0 for t in img):
            yield bits((c & mask).bit_count() % 2 for c in cols)
    for p in basis[2:]:
        ij = [
            (i, j) for i in range(3) for j in range(i) if (roots[i] - roots[j]) % p == 0
        ]
        if not ij:
            continue
        assert len(ij) == 1
        i, j = ij[0]
        h = 3 - i - j
        # h is the separated root. w and u encode valuation and unit bits.
        w = coord(1 << basis.index(p))
        u = coord(
            bits((pow(a, (p - 1) // 2, p) == p - 1) ^ ((p, a) in flips) for a in basis)
        )
        yield w[h]
        if pow(roots[i] - roots[h], (p - 1) // 2, p) == 1:
            yield u[h]
        else:
            yield w[i] ^ ((val(roots[i] - roots[j], p) % 2) * u[h])


def data(m, n):
    assert m > n > 0 and (m + n) % 2 and gcd(m, n) == 1
    u, v, w = m * m - n * n, 2 * m * n, m * m + n * n
    return u, v, w, u + v, u - v


def models(m, n):
    u, v, w, _, _ = data(m, n)
    return [
        (0, -(u**4), -(v**4)),
        (0, -2 * u * v, -w * w),
        (0, 2 * u * v, -w * w),
        (0, -u * u, -v * v),
    ]


def basis_for(m, n, index):
    u, v, w, L, H = data(m, n)
    xs = [u, v]
    if index != 3:
        xs.append(w)
    if index != 1:
        xs.append(L)
    if index != 2:
        xs.append(H)
    return [-1] + sorted({p for x in xs for p in factors(x)})


def dims(m, n, flip=(), indices=(0, 1, 2, 3), trace=False):
    """Curve indices 0,1,2,3 refer to E4, E+, E-, E2, respectively."""
    curves = models(m, n)
    answer = []
    for i in indices:
        base = basis_for(m, n, i)
        mat = list(equations(curves[i], base, flip, trace))
        dim = len(base) * 2 - rank(mat)
        if trace:
            print(base, curves[i], dim, len(base) * 2, rank(mat))
        assert dim >= 2, (m, n, i, dim)
        answer.append(dim)
    return answer
