from rank import *


def localp(R, p):
    if p < 0:
        for t in R + [min(R) - 1]:
            yield tuple(int(r > t) for r in R)
        return
    if p == 2:
        maxord = max(int(ZZ(x - y).valuation(2)) for x, y in choose(R, 2))
        for r in R:
            for e in range(-4, maxord + 5):
                m = 2 ** max(0, -e)
                for k in (1, 3, 5, 7):
                    t = m * r + k * (2 ** max(0, e))
                    if t not in [s * m for s in R]:
                        yield tuple(c((t - m * s) * m, p) for s in R)
        return
    for t in range(4):
        yield (t,) * 7

    def part(I, r, e):
        sc = p**e
        V = [None if j in I else c(r - R[j], p) for j in range(7)]
        D = {}
        for j in I:
            assert (R[j] - r) % sc == 0
            u = ((R[j] - r) // sc) % p
            D.setdefault(u, []).append(j)
        if len(I) == 1:
            j = next(iter(I))
            for w in range(4):
                V[j] = w
                yield tuple(V)
            return
        for u in D:
            yield from part(D[u], r + u * sc, e + 1)
        if p >= 2500:
            for s in prodtuples([0, 1], repeat=len(D)):
                for i, w in zip(D.values(), s):
                    for j in i:
                        V[j] = 2 * (e % 2) + w
                yield tuple(V)
        else:
            for u in range(p):
                if u in D:
                    continue
                for j in I:
                    V[j] = c(r + u * sc - R[j], p)
                yield tuple(V)

    yield from part(list(range(7)), 0, 0)


def affine(R, eq, ts):
    U = [-1] + primes([a for a, _ in eq] + [a - b for a, b in choose(R, 2)])
    pp = sorted(set(U) | set(map(int, prime_range(2, 100))))
    r = list(map(int, R))

    def local(p):
        lim = [(cq(q, p), J) for q, J in eq]
        ref = [tuple(cq(t - i, p) for i in R) for t in ts]
        OK = {
            b
            for b in localp(r, p)
            if all(reduce(xor, (b[i] for i in J)) == v for v, J in lim)
        }
        assert all(t in OK for t in ref)
        return [[i ^ j for i, j in zip(c, ref[0])] for c in OK]

    M = rankmat(7, U, pp, local)
    print("affine", M.ncols(), M.rank(), M.right_nullity(), flush=True)
    assert M.right_nullity() == 1


if __name__ == "__main__":
    for data in CASE:
        print(data)
        R, eq, ts, L, B = get(data)
        affine(R, eq, ts)
