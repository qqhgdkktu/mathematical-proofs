"""Exact certificates for the chapter on primitive determinants. Python 3.10+."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, isqrt, prod

if not __debug__:
    raise RuntimeError("Run without -O")


def basic_checks():
    # The discriminant for six extremal points on [0,1].
    s, t = Q(2, 3), Q(1, 21)  # a+b, ab
    disc = 16*t*(s*s - 4*t)**2 * 4*(1-s+t)**4 / 2**30
    assert disc == Q(1, 259356749904)
    assert 168000000000**6 < (2**35 / disc)**3 * 2**5

    # Dyadic factor in the shared-origin bound.
    exponents = []
    for a in range(8):
        for b in range(8-a):
            c = 7-a-b
            if b > 2 or (b == 2 and c):
                continue
            exponents.append(4*sum(comb(t, 2) for t in (a, b, c)) + 6*a)
    assert min(exponents) == 40
    for v in product((-1, 0, 1), repeat=6):
        a, rest = v[0], v[1:]
        q, s = sum(map(abs, rest)), sum(rest)
        assert (q-s*s)//2 - 2*a*s <= q//2 + 2*abs(a) <= 4
    print("Vandermonde constant and shared-origin costs verified")


# Rows are test points scaled by 10**10. The row number is the sign count z.
F_POINTS = [
    [463773261, 1769363731, 3675429491, 5829623169, 7833702250, 9316996986, 10**10],
    [-10**10, 712831370, 2577091678, 5003525456, 7376141303, 9168136664, 10**10],
    [-10**10, -7882928034, 1257092437, 3955820723, 6798038979, 8981559851, 10**10],
    [-10**10, -8478706736, -5122652207, 2613772714, 6091549019, 8759954379, 10**10],
]
H_POINTS = [
    [894723259, 3443711766, 5781689608, 6325077896, 6846752424, 8708045047, 10**10],
    [-10**10, 1648215476, 4581010266, 5321025352, 6019521362, 8394205752, 10**10],
    [-10**10, -5994203307, 3090398276, 4141320788, 5087526671, 8053890792, 10**10],
    [-10**10, -7050080632, -2326306995, 2430445706, 3881928266, 7631565444, 10**10],
]
K = [36623000000000000, 11372000000000, 125460000000, 17720000000]
L = [1700100000000000000, 319620000000000, 19928000000000, 47257000000000]


def tangent(point, z, powers):
    t = [Q(x, 10**10) for x in point]
    assert len(t) == 7 and t == sorted(set(t))
    assert -1 <= t[0] and t[-1] <= 1 and all(t) and sum(x < 0 for x in t) == z
    value = prod(map(abs, t))**3
    grad = [3/x for x in t]
    for (i, j), w in powers.items():
        value *= (t[j]-t[i])**w
        grad[i] += w/(t[i]-t[j])
        grad[j] += w/(t[j]-t[i])
    r = 0
    for x, g in zip(t, grad):
        lo, hi = (-1, 0) if x < 0 else (0, 1)
        r += max(g*(lo-x), g*(hi-x))
    assert 0 <= r < Q(1, 10**5)
    return value/(1-r)


def radius():
    assert 402**7 < L[0]
    f_powers = {e: 4 for e in combinations(range(7), 2)}
    h_powers = Counter()
    for omitted in range(7):
        indices = [i for i in range(7) if i != omitted]
        h_powers.update(combinations(indices[:3], 2))
        h_powers.update(combinations(indices[3:], 2))
    assert (21+sum(f_powers.values()), 21+sum(h_powers.values())) == (105, 63)
    for z in range(4):
        f = tangent(F_POINTS[z], z, f_powers)
        h = tangent(H_POINTS[z], z, h_powers)
        assert K[z]**30 * f**6 < 2**754
        assert L[z]**6 * h**2 < 2**140
        print("z", z, "verified K", K[z], "L", L[z])


def matchings(vertices):
    i, j, k, l = vertices
    return ((i, j), (k, l)), ((i, k), (j, l)), ((i, l), (j, k))


def angular(n):
    if n == 7:
        seed, bound = [Q(203, 100000), Q(3725, 100000)], 6*10**20
    elif n == 8:
        seed, bound = [Q(208, 100000), Q(26, 1000), Q(245, 1000)], 2*10**33
    else:
        raise ValueError(n)
    t = [Q(0), *seed, *([Q(1)] if n % 2 else []), *(1/x for x in reversed(seed)), None]
    N, S = n-1, 200
    D = comb(n-2, 2)*S
    edges = list(combinations(range(n), 2))
    dot = {(i, j): 1+t[i]*t[j] if j < N else t[i] for i, j in edges}
    assert [e for e in edges if not dot[e]] == [(0, N)]

    def size(pair):
        # A nonnegative integer for choosing weights only.
        x = prod(dot[e] for e in pair)
        return isqrt(10**18*x.numerator//x.denominator)

    coeff = Counter()

    def entropy(a, b, multiplier=1):
        # Record multiplier*h(a,b) as a sum of integer multiples of log d.
        assert type(a) is int and type(b) is int and min(a, b) >= 0
        coeff[a+b] += (a+b)*multiplier
        coeff[a] -= a*multiplier
        coeff[b] -= b*multiplier

    A = Counter()
    for vertices in combinations(range(n), 4):
        for P, Qpair in combinations(matchings(vertices), 2):
            # Reflect the seed configuration to make complementary choices agree.
            def select(pair):
                if vertices > tuple(N-i for i in reversed(vertices)):
                    pair = [(N-j, N-i) for i, j in pair]
                return size(pair)
            u, v = select(P), select(Qpair)
            a = 2*round(Q(S*u, 2*(u+v)))
            b = S-a
            entropy(a, b, 2)
            for pair, weight in [(P, a), (Qpair, b)]:
                for edge in pair:
                    assert dot[edge] or weight == 0
                    A[edge] += weight
    assert A[0, N] == 0

    # Coefficients of log t_i. First choose all nonadjacent gap weights,
    # then use the adjacent gaps to eliminate each remaining coefficient.
    g = [0]+[A[i, N]-D for i in range(1, N)]
    for i, j in combinations(range(1, N), 2):
        z = t[i]*t[j]
        nu = round(A[i, j]*z/(1+z))
        entropy(nu, A[i, j]-nu)
        g[i] += nu
        g[j] += nu-D
        if j > i+1:
            b = round(D*t[i]/(t[j]-t[i]))
            entropy(D, b)
            g[i] += b
            g[j] -= b
    for i in range(1, N-1):
        b = -g[i]
        entropy(D, b)
        g[i] += b
        g[i+1] -= b
    assert not any(g) and coeff[0] == 0
    left = prod(d**w for d, w in coeff.items() if w > 0)
    right = prod(d**(-w) for d, w in coeff.items() if w < 0)
    m = (n-2)//2
    assert left > right*bound**(S*m)
    print("n", n, "verified angular constant", bound)


if __name__ == "__main__":
    basic_checks()
    radius()
    angular(7)
    angular(8)
