"""Two genus-17 Hasse failures. Python 3.10+, standard library only."""
from fractions import Fraction as Q
from math import isqrt, prod
from itertools import combinations

# The roots for 1+ab, 1+ac, 1+bc are h/w,h/l,h/j.
# Default v=1 at bad primes. The first list is from rStation 261 v2, Section 4.
DATA = (
    (1012, 45, 1013, 1011, (109, 137, 197), 73,
     {5: 31, 7: 3674, 11: 5, 23: 2, 337: 1685, 967: 12}),
    (3536, 48777, 48905, 8345, (31, 67, 131, 263), 31,
     {2: 2, 7: None, 17: 3, 23: None, 229: 2, 52313: 2}),
)


def factors(n):
    n = abs(n)
    assert n
    d = 2
    while d*d <= n:
        if n % d == 0:
            yield d
            while n % d == 0:
                n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        yield n


def support(values):
    return {p for x in values for d in (x.numerator, x.denominator)
            for p in factors(d)}


def mod(x, p):
    return x.numerator * pow(x.denominator, -1, p) % p


def chi(x, p):
    symbol = pow(x, (p-1)//2, p)
    return -1 if symbol == p-1 else symbol


def padic(x, p):
    # x and numerator times denominator have the same square class.
    assert x
    n = x.numerator * x.denominator
    while not n % (p*p):
        n //= p*p
    return n % 8 == 1 if p == 2 else chi(n, p) == 1


def constants(l, j, w, h):
    assert l*l+j*j == w*w
    A, B, C = [Q(h, d)**2-1 for d in (w, l, j)]
    t = A*B*C
    m = Q(isqrt(t.numerator), isqrt(t.denominator))
    assert m*m == t and m != 0 and len({A, B, C}) == 3
    a, b, c = m/C, m/B, m/A
    assert (a*b, a*c, b*c) == (A, B, C)
    k = 1+A
    assert (B-A)*(C-A) == k*k
    N = t+1
    K = 4*k*(t-A)
    roots = (N, K/N, -4*A*k, (A-t)/A)
    assert len({0, *roots}) == 5
    R = Q(h*h-w*w, l*j)
    R2 = Q(j*(h*h-j*j), l*(h*h-l*l))
    assert k*R*R == t-A
    print("triple", a, b, c, "ratios", R, R2)
    return A, B, C, k, N, K, roots


def local(A, N, roots, exceptions):
    coeff = (-1, N, 1, A)
    bad = {2} | support([*coeff, *roots, *(a-b for a, b in combinations(roots, 2))])
    print("bad primes", len(bad), sorted(bad))
    assert set(exceptions) <= bad

    def squares(z):
        return [s*(z-t) for s, t in zip(coeff, roots)]
    assert min(squares(1)) > 0
    for p in sorted(bad):
        v = exceptions.get(p, 1)
        z = N+5*p**4 if v is None else Q(v*v)
        assert all(padic(i, p) for i in [z]+squares(z)), (p, z)
    good = 0
    for p in range(3, 2000, 2):
        if p in bad or next(factors(p)) != p:
            continue
        sq = {j*j % p for j in range(p)}
        pairs = [(mod(s, p), mod(t, p)) for s,t in zip(coeff, roots)]
        assert len({t for _,t in pairs} | {0}) == 5
        for z in sq:
            vals = [s*(z-t) % p for s,t in pairs]
            if all(y in sq for y in vals):
                # If a radical vanishes, use its simple zero to lift.
                assert vals.count(0) <= 1 and (0 not in vals or z)
                break
        else:
            raise AssertionError(p)
        good += 1
    print("good odd primes below 2000", good, "all soluble")


def descent(A, B, C, k, N, K, roots, places, orbit):
    gens = [-1] + sorted(support([B-A, B-C]))
    print("support generators", *gens)
    signs = []
    for p in dict.fromkeys((*places, orbit)):
        assert p > 2 and next(factors(p)) == p
        a, b, c, r, n, t = [mod(x, p) for x in (A, B, C, k, N, K)]
        assert (a*b*c*r*n*t*(a-b)*(a-c)*(b-c)) % p != 0
        # A pole of z would force -1, N and A to be local squares.
        assert -1 in [chi(x, p) for x in (-1, n, a)]
        sq = {x*x % p for x in range(p)}
        residues = []
        for u in range(1, p):
            if a*u % p not in sq:
                continue
            z = a*(u-r)**2*pow(u, -1, p) % p
            if all(x % p in sq for x in (n-z, n*z-t, z+4*a*r, a*z+a*b*c-a)):
                residues.append(u)
        vals = {chi(u+b-a,p) for u in residues}
        assert vals in ({1}, {-1})
        sign, = vals
        print("p", p, "U", *residues, "symbol", sign, "B", chi(b,p))
        if p in places:
            signs.append(sign)
        if p == orbit:
            assert chi(b,p) == -sign
    assert prod(signs) == -1
    for d in gens:
        assert prod(chi(d,p) for p in places) == 1, d
    print("character obstruction", prod(places))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    for l, j, w, h, places, orbit, exceptions in DATA:
        a, b, c, k, n, t, roots = constants(l, j, w, h)
        local(a, n, roots, exceptions)
        descent(a, b, c, k, n, t, roots, places, orbit)
    print("Both certificates passed.")
