"""Exact example for the coupled diagonals. Python 3.10+, standard library.

The four-square and five-square exclusions use only the first Selmer computation.
The other two Selmer groups give a separate comparison with individual ratios.
They do not construct rational points of infinite order.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import gcd, isqrt, prod


def prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def square(x):
    n = x.numerator * x.denominator
    return n >= 0 and isqrt(n) ** 2 == n


def squareclass(x, primes):
    """Signed squarefree representative, certifying support along the way."""
    assert x
    n = x.numerator * x.denominator
    out = -1 if n < 0 else 1
    n = abs(n)
    for p in primes:
        while n % p == 0:
            n //= p
            out = out // p if out % p == 0 else out * p
    assert n == 1
    return out


def loc(x, p):
    """Binary coordinates for real (p = -1) and p-adic squareclasses."""
    assert x
    if p == -1:
        return int(x < 0)
    n = x.numerator * x.denominator
    bit = 0
    while n % p == 0:
        n //= p
        bit ^= 1
    if p == 2:
        return bit + {1: 0, 3: 2, 5: 4, 7: 6}[n % 8]
    return bit + (0 if pow(n, (p - 1) // 2, p) == 1 else 2)


def reduce_bits(v, basis):
    for k in sorted(basis, reverse=True):
        if (v >> k) & 1:
            v ^= basis[k]
    return v


def kernel(columns):
    pivots, answer = {}, []
    for i, v in enumerate(columns):
        t = 1 << i
        while v:
            k = v.bit_length() - 1
            if k not in pivots:
                pivots[k] = (v, t)
                break
            v0, t0 = pivots[k]
            v ^= v0
            t ^= t0
        if not v:
            answer.append(t)
    return answer


def candidates(a, b, p):
    roots = [0, -a, -b]
    yield from roots
    if p > 0:
        for i in range(40):
            for t in roots:
                for s in range(-39, 40):
                    if s % p:
                        yield t + s * p**i


def image(a, b, p):
    """Saturate the known local dimension using exhibited local points."""
    dim = 1 if p == -1 else 3 if p == 2 else 2
    basis = {}
    for x in candidates(a, b, p):
        f = [x, x + a, x + b]
        if 0 in f:
            f[f.index(0)] = prod(t for t in f if t)
        if loc(prod(f), p):
            continue
        v = loc(f[0], p) + 8 * loc(f[1], p)
        u = reduce_bits(v, basis)
        if u:
            basis[u.bit_length() - 1] = u
            if len(basis) == dim:
                return basis
    raise AssertionError(f"Local span not certified at {p}")


def selmer(a, b, primes):
    """E: y^2=x(x+a)(x+b). Return pairs of signed squarefree classes."""
    assert a and b and a != b
    assert 2 in primes and len(set(primes)) == len(primes)
    assert all(map(prime, primes))
    squareclass(a * b * (a - b), primes)
    support = [-1] + primes
    n = len(support)
    columns = [0] * (2 * n)
    for p in support:
        basis = image(a, b, p)
        for i, q in enumerate(support):
            for j in (0, 1):
                k = i + j * n
                v = loc(q, p) << (3 * j)
                columns[k] = (columns[k] << 6) | reduce_bits(v, basis)

    def decode(v):
        return prod(q for i, q in enumerate(support) if (v >> i) & 1)

    return [(decode(v), decode(v >> n)) for v in kernel(columns)]


def order(a, b, p):
    assert prime(p) and (2 * a * b * (a - b)) % p
    squares = {i**2 % p for i in range(1, p)}
    values = (x * (x + a) * (x + b) % p for x in range(p))
    return 1 + sum(1 if not f else 2 if f in squares else 0 for f in values)


def local_check(N, K, L, J, A):
    # z itself must be a square, in addition to the four linear factors.
    roots = (N, K / N, L, J)
    coeff = (-1, N, 1, A)
    bad = [2, 3, 5, 7, 11, 13, 17, 19, 23, 71, 109, 173, 229,
           281, 307, 373, 1129, 1669, 9781, 11437, 52313, 235181, 687457]
    assert all(map(prime, bad))
    for x in roots + coeff + tuple(x - y for x, y in combinations(roots, 2)):
        squareclass(x, bad)

    def factors(z):
        return (z, N - z, N * z - K, z - L, A * (z - J))

    assert all(x > 0 for x in factors(1))
    for p in bad:
        if p in (7, 23):
            z = N + 5 * p**4
        else:
            v = {2: 2, 17: 3, 229: 2, 52313: 2}.get(p, 1)
            z = v * v
        assert all(x and loc(x, p) == 0 for x in factors(z))

    good, branch = 0, []
    for p in range(3, 2001, 2):
        if not prime(p) or p in bad:
            continue
        good += 1

        def mod(x):
            return x.numerator * pow(x.denominator, -1, p) % p

        rr, cc = tuple(map(mod, roots)), tuple(map(mod, coeff))
        sq = {x * x % p for x in range(p)}
        hits = []
        for v in range(1, p):
            vals = [(v * v - r) * c % p for r, c in zip(rr, cc)]
            if all(x in sq for x in vals):
                hits.append((vals.count(0), v))
                if not hits[-1][0]:
                    break
        assert hits
        zeros, v = min(hits)
        assert zeros <= 1
        if zeros:
            branch.append((p, v))
    assert good == 285 and branch == [(41, 16), (89, 4)]
    print("Local checks:", len(bad), "bad,", good, "small good, branch lifts", branch)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    T1 = Q(-141795157, 66336720)
    T2 = Q(-18262840455, 8542647152)
    T3 = Q(23616519680, 52002574233)
    u, v, r = Q(8345, 3536), Q(8345, 48777), Q(1669, 9781)
    assert (1 + T1*T2, 1 + T1*T3, 1 + T2*T3) == (u*u, v*v, r*r)
    assert 1/u**2 + 1/v**2 == 1/r**2
    m, A, k = T1*T2*T3, T2*T3, r*r
    M = Q(27121250, 11805667)
    assert m == Q(24499930, 11805667) and M*M == m*m - A
    N, K, L, J = m*m + 1, 4*k*M*M, -4*A*k, -M*M/A
    assert K == L*J and K != N*N
    l1 = M/r
    l2 = abs(u**3*(v*v - 1)/(v**3*(u*u - 1)))
    assert (l1, l2) == (Q(16250, 1207), Q(112622614, 201977))
    print("Ratios:", l1, l2)
    local_check(N, K, L, J, A)
    c = -N*A
    h = Q(1363214876792929309, 2534860510)
    a, b = 7734972586581374904, -192461150232078221
    assert (h*h*c*(N-K/N), h*h*c*(N-J)) == (a, b)
    primes = [2, 3, 7, 11, 23, 229, 307, 13, 19, 109, 1129, 235181,
              5, 173, 373, 11437, 687457]
    s = selmer(a, b, primes)
    assert s == [(-364823585526, 1374), (265519349, 507355759156061)]
    assert (order(a, b, 29), order(a, b, 31)) == (36, 28)
    assert not any(map(square, (N, K/N, J)))
    print("Mixed cubic Selmer basis:", s, "orders 36, 28")
    # Comparison with the two ratios. These computations are independent
    # of the preceding mixed cubic obstruction.
    n, d = l1.as_integer_ratio()
    p1 = [2, 3, 5, 7, 11, 13, 17, 23, 71, 307, 1129, 235181]
    s1 = selmer(n**4, d**4, p1)
    assert s1 == [(-15691, 429), (-1, 10131), (1, 265519349)]
    assert squareclass(2*n*d, p1) == 15691
    print("First ratio, isogenous Selmer basis:", s1)
    n, d = l2.as_integer_ratio()
    p2 = [2, 3, 5, 7, 11, 13, 17, 19, 23, 71, 109, 173, 281, 307,
          373, 11437, 52313, 687457]
    s2 = selmer((n*n+d*d)**2, 4*n*n*d*d, p2)
    assert s2 == [(-1, 1), (15691, 1), (507355759156061, 507355759156061)]
    assert squareclass(n*n+d*d, p2) == 507355759156061
    print("Second ratio Selmer basis:", s2)


if __name__ == "__main__":
    main()
