from read import *
from functools import lru_cache


def primes(B):
    H = {2}
    for i in B:
        for n in (QQ(i).numerator(), QQ(i).denominator()):
            H.update(map(int, n.prime_divisors(proof=True)))
    return sorted(H)


def testprimes(r):
    return primes([i - j for i, j in choose(r, 2)])


def ident(B):
    # independent normalization X=product(B) u, scale by common square root
    W = [-prod(B) / i for i in B]
    den = ZZ(lcm(*(w.denominator() for w in W)))
    G = ZZ(gcd(*(int(w * den) for w in W)))
    q = QQ(G) / den
    M = prod(r ** (e // 2) for r, e in q.factor())
    U = [ZZ(w / M**2) for w in W]
    assert prod(-v for v in U).is_square()
    H = testprimes(U)
    return list(map(int, U)), H


def dims(p):
    return 1 if p < 0 else 3 if p == 2 else 2


@lru_cache(maxsize=200000)
def c(x, p):
    if p < 0:
        return int(x < 0)
    assert x
    e = 0
    while x % p == 0:
        x //= p
        e ^= 1
    if p == 2:
        return 4 * e + ((x % 4) // 2) + 2 * int(x % 8 in (3, 5))
    return 2 * e + int(pow(x, (p - 1) // 2, p) != 1)


def cq(x, p):
    return c(int(x.numerator() * x.denominator()), p)


def unpack(v, d):
    return [i >> j & 1 for i in v for j in range(d)]


def rankmat(coords, qs, pp, local):
    allrows = []
    for p in pp:
        l = local(p)
        D = dims(p)
        loc = matrix(GF(2), [unpack(v, D) for v in l])
        M = matrix(GF(2), [unpack([c(q, p)], D) for q in qs]).transpose()
        B = block_diagonal_matrix([M] * coords)
        allrows.extend((loc.right_kernel().basis_matrix() * B).rows())
    return matrix(GF(2), allrows)


def localbd(W, p):
    D = dims(p)

    def trials():
        yield from reversed(W)
        yield 0
        if p < 0:
            return
        zz = Random(5501)
        depth = {0, 1, 2, 3}
        for a, b in choose(W, 2):
            depth.update([int(ZZ(a - b).valuation(p)) + k for k in range(3)])
        for i in range(5000):
            a = zz.choice(W)
            j = zz.choice(sorted(depth))
            yield a + p**j * zz.randrange(1, p * (8 if p == 2 else 2))

    target = 2 * D
    V = VectorSpace(GF(2), 4 * D)
    M = V.subspace([])
    L = []
    for x in trials():
        F = [x - v for v in W]
        if 0 in F:
            F[F.index(0)] = prod(t for t in F if t)
        codes = [c(t, p) for t in F]
        if reduce(xor, codes) != 0:
            continue
        # project by dropping first coordinate instead of last
        row = V(unpack(codes[1:], D))
        if row in M:
            continue
        L.append(codes[1:])
        M += V.subspace([row])
        if M.dimension() == target:
            return L
    raise ValueError((p, M.dimension(), target))


def rank(B):
    W, H = ident(B)
    P = [-1] + H
    M = rankmat(4, P, P, lambda p: localbd(W, p))
    print("descent", len(H), M.ncols(), M.rank(), M.right_nullity(), flush=True)
    assert M.right_nullity() == 5


if __name__ == "__main__":
    for data in CASE:
        print(data)
        R, eq, ts, L, B = get(data)
        rank(B)
