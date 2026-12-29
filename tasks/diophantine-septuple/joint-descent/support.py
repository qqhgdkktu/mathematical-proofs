"""Generate Gaussian representatives, the compatibility graph and all seven-cliques."""

from collections import Counter, defaultdict
from functools import cache
from math import gcd, isqrt, prod

if not __debug__:
    raise RuntimeError("Run without -O")

LIMIT = 37
P = tuple(p for p in range(2, LIMIT + 1) if all(p % j for j in range(2, isqrt(p) + 1)))
INERT = tuple(p for p in P if p % 4 == 3)
SPLIT = tuple(p for p in P if p % 4 == 1)
PI = {
    p: next(
        (a, b)
        for a in range(1, isqrt(p) + 1, 2)
        for b in range(2, isqrt(p) + 1, 2)
        if a * a + b * b == p
    )
    for p in SPLIT
}
ORIGIN = (1, 1)


def mul(x, y):
    a, b = x
    c, d = y
    return a * c - b * d, a * d + b * c


def conj(x):
    return x[0], -x[1]


def norm(x):
    return x[0] * x[0] + x[1] * x[1]


def valuation(x, p):
    assert x
    e = 0
    while x % p == 0:
        x //= p
        e += 1
    return e, x


def sf(n):
    assert n > 0
    k = prod(p for p in P if valuation(n, p)[0] % 2)
    assert isqrt(n // k) ** 2 * k == n
    return k


def xor(a, b):
    return a * b // gcd(a, b) ** 2


def edge(i, j):
    return xor(i[0], j[0]), xor(i[1], j[1])


def pairs(T):
    return {edge(i, j) for i in T for j in (ORIGIN, *T) if i != j}


def canonical(T):
    # Only differences are used. The base may be any one of these vertices.
    A = (ORIGIN, *T)
    return min(tuple(sorted(edge(i, j) for i in A if i != j)) for j in A)


def ideals(p):
    yield 1, 0
    if p in INERT:
        yield p, 0
        return
    if p == 2:
        yield 1, 1
        yield 2, 0
        return
    z = PI[p]
    for e in range(1, 4):
        yield z
        yield conj(z) if e % 2 else (p, 0)
        z = mul(z, PI[p])


def representatives():
    def visit(j, h):
        if j == len(P):
            if norm(h) > 1:
                yield h
                yield -h[1], h[0]
        else:
            for z in ideals(P[j]):
                yield from visit(j + 1, mul(h, z))

    yield from visit(0, (1, 0))


@cache
def dyadic(a, b):
    for t in range(0, 64, 2):
        z = (a * (1 - 6 * t * t + t**4) - 4 * b * t * (1 - t * t)) % 64
        if not z % 16:
            return True
        v, u = valuation(z, 2)
        if v % 2 == 0 and u % 8 in (1, 7):
            return True
    return False


@cache
def inert(a, b, p):
    return a == 0 or any(
        (a * (1 - 6 * t * t + t**4) - 4 * b * t * (1 - t * t)) % p == 0
        for t in range(p)
    )


@cache
def ip(p):
    a, b = PI[p]
    h = -a * pow(b, -1, p) % p
    for i in range(2, 8):
        h = (h - (h * h + 1) * pow(2 * h, -1, p**i)) % p**i
    assert (h * h + 1) % p**7 == 0
    return h


def split(a, b, p):
    i, x = valuation(a + b * ip(p), p)
    j, y = valuation(a - b * ip(p), p)
    assert i + j <= 6
    if (i % 2 == 0 and pow(2 * x, (p - 1) // 2, p) == 1) or (
        j % 2 == 0 and pow(2 * y, (p - 1) // 2, p) == 1
    ):
        return True
    if (i - j) % 4:
        return False
    return i % 2 == 0 or pow(-x * pow(y, -1, p), (p - 1) // 4, p) == 1


def local(h):
    a, b = h
    if (a | b) % 4 == 0:
        a //= 4
        b //= 4
    if not dyadic(a % 64, b % 64):
        return False
    for p in INERT:
        if (
            a % p == b % p == 0
            and (a % (p * p) or b % (p * p))
            and not inert(a // p % p, b // p % p, p)
        ):
            return False
    d = a * a + b * b
    return all(d % p != 0 or split(a, b, p) for p in SPLIT)


# Tunnell coefficients. No test above CUTOFF. For odd n use the divisor
# formulas for x^2+2y^2 or x^2+4y^2. The independent program sums directly.
CUTOFF = 50000000


def primes_to(n):
    marks = bytearray([1]) * (n + 1)
    for t in range(2, isqrt(n) + 1):
        if marks[t]:
            marks[t * t :: t] = bytes(1 + (n - t * t) // t)
    return [p for p in range(3, n + 1, 2) if marks[p]]


TRIAL = primes_to(isqrt(CUTOFF))


def ways(n, odd):
    assert n % 2 == 1
    r = 2
    for p in TRIAL:
        if p * p > n:
            break
        if n % p:
            continue
        e, n = valuation(n, p)
        if p % 8 >= 5 if odd else p % 4 == 3:
            if e % 2:
                return 0
        else:
            r *= 1 + e
    if n > 1:
        if n % 8 >= 5 if odd else n % 4 == 3:
            return 0
        r *= 2
    return r


def coeff(k):
    if k > CUTOFF:
        return None
    n = k if k % 2 else k // 2
    if k % 2 and k % 8 in (5, 7) or k % 2 == 0 and n % 4 == 3:
        return 0
    return sum(
        (1 if z == 0 else 2) * (-1) ** z * ways(n - 8 * z * z, k % 2)
        for z in range(isqrt(n // 8) + 1)
    )


def coefficients():
    keys = [1]
    for p in P:
        keys += [x * p for x in keys]
    return {k: coeff(k) for k in sorted(keys)}


@cache
def strong(h):
    k = isqrt(norm(h))
    # 2k(k+x) has squarefree part supported on 2k
    return k, 1 if k + h[0] == 0 else sf(2 * k * (k + h[0]))


def dy(h):
    a, b = h
    r = a % 256, b % 256
    # odd real units can be divided out up to sign and squares
    for u in r:
        if u % 2:
            t = pow(u, -1, 256) * (1 if u % 8 in (1, 7) else 3)
            return tuple(v * t % 256 for v in r)
    return r


def lok2(x, y):
    a, b = mul(x, conj(y))
    if (a | b) % 4 == 0:
        a //= 4
        b //= 4
    return dyadic(a % 64, b % 64)


def inertkey(z, p):
    a, b = z
    h = not (a % p or b % p)
    if h:
        a //= p
        b //= p
    return (int(h), a * pow(b, -1, p) % p if b % p else p)


def inertok(x, y, p):
    h, a = x
    g, b = y
    if g == h:
        return True
    u, v = mul((1, 0) if a == p else (a, 1), (1, 0) if b == p else (b, -1))
    return inert(u % p, v % p, p)


def spkey(z, p):
    a, b = z
    t = b * ip(p)

    def part(x):
        j, r = valuation(x, p)
        assert j <= 3
        return j, pow(r, (p - 1) // 4, p)

    return part(a + t), part(a - t)


def spok(x, y, p):
    ((i, u), (j, v)), ((m, r), (n, s)) = x, y
    i += n
    j += m
    if i == j == 0:
        return True
    u = u * s % p
    v = v * r % p
    if (i % 2 == 0 and 2 ** ((p - 1) // 2) * u * u % p == 1) or (
        j % 2 == 0 and 2 ** ((p - 1) // 2) * v * v % p == 1
    ):
        return True
    if (i - j) % 4:
        return False
    return i % 2 == 0 or ((-1) ** ((p - 1) // 4) * u - v) % p == 0


def graphs(H):
    E = [(1 << len(H)) - 1] * len(H)

    def restrict(key, ok, *args):
        B = defaultdict(int)
        L = [key(x, *args) for x in H]
        for i, t in enumerate(L):
            B[t] |= 1 << i
        M = {t: sum(v for z, v in B.items() if ok(t, z, *args)) for t in B}
        for i, t in enumerate(L):
            E[i] &= M[t]

    restrict(dy, lok2)
    for p in INERT:
        restrict(inertkey, inertok, p)
    for p in SPLIT:
        restrict(spkey, spok, p)
    return E


@cache
def weak(D):
    # Only the three elementary capacity bounds in the note.
    return sum(d % 3 == 2 for d in D) <= 2 and all(
        sum(d % p == 0 for d in D) <= 2 for p in (2, 5, 13, 29, 37)
    )


def enumerate_lists(tc, output=None):
    raw = [h for h in representatives() if local(h)]
    H = sorted(
        (h for h in raw if (sf(norm(h)) != 1 or not tc[isqrt(norm(h))])),
        key=lambda h: (sf(norm(h)) != 1, sf(norm(h)), norm(h), h),
    )
    assert len(H) == len(set(H))
    D = [sf(norm(h)) for h in H]
    k = [isqrt(norm(h) // d) for h, d in zip(H, D)]
    ls = [strong(x) if d == 1 else None for x, d in zip(H, D)]
    n = len(H)
    print("origin local, vertices, square norms", len(raw), n, D.count(1), flush=True)
    V = graphs(H)
    assert all((v >> i) & 1 == int(local((norm(H[i]), 0))) for i, v in enumerate(V))
    Z = [0] * n
    for i in range(n):
        v = V[i] >> i
        u = 0
        while v:
            z = v & -v
            v -= z
            j = i + z.bit_length() - 1
            if D[i] == D[j]:
                K = xor(xor(k[i], k[j]), D[i])
                if K == 1:
                    continue
                if tc[K]:
                    if D[i] == 1 and xor(ls[i][1], ls[j][1]) != 2:
                        continue
                    Z[i] |= 1 << j
            if D[i] != 1 and not weak((D[i], D[j])):
                continue
            u |= z
        V[i] = u << i
    print(
        "edges including forced, forced",
        sum(x.bit_count() for x in V),
        sum(x.bit_count() for x in Z),
        flush=True,
    )
    count = Counter()
    cd = Counter()
    rows = set()
    other = defaultdict(list)

    def rec(A, B, r, T):
        count[len(A)] += 1
        if len(A) == 7:
            cd[len(T)] += 1
            row = tuple(ls[u] for u in A if D[u] == 1)
            assert len(set(m for m, s in row)) == len(row)
            rows.add(row)
            if T:
                other[row].append(tuple(H[u] for u in A))
            if output is not None:
                output.write(
                    " ".join(str(x) for h in sorted(H[u] for u in A) for x in h) + "\n"
                )
            return
        while B:
            x = B & -B
            i = x.bit_length() - 1
            t = r + sum(bool(x & Z[j]) for j in A)
            L = T + (D[i],) if D[i] != 1 else T
            if t <= 1 and weak(L):
                rec(A + (i,), B & V[i], t, L)
            B -= x

    rec((), (1 << n) - 1, 0, ())
    W = {canonical(T) for T in rows}
    print("prefix", sorted(count.items()), "nonsquares", sorted(cd.items()), flush=True)
    print(
        "lists",
        len(rows),
        "orbits",
        len(W),
        "sizes",
        sorted(Counter(map(len, W)).items()),
        flush=True,
    )
    return W, other
