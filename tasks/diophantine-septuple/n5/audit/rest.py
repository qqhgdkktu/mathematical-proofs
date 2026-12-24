from affine import *


def verify(T, d):
    d = A[d]
    T = [A[int(i)] for i in T]
    k = prod(T)
    s = sum(T)
    E = [u * v for u, v in choose(T, 2)]
    h = sum(E)
    n = 1 + sum(sqrt((1 + u) * (1 + v)) for u, v in choose(E, 2))
    S = QQ["x"]
    v = S.gen()
    # Define the two abscissae directly via secant slopes.
    u = (v - n) ** 2
    F = lambda r: prod(r + c for c in E)
    H = F(v) + F(n) - (h + v + n) * u
    f = 2 * H
    w = (H * H - 4 * F(v) * F(n)) // u
    assert w * u == H * H - 4 * F(v) * F(n)
    g = k * k * u + k * d * f + d * d * w
    a = k + n * d
    z0 = g[1] / (2 * a)
    assert g[2] == a * a and g[0] != z0 * z0
    z = [z0] + [a * r + sg * sqrt(g(-r)) for r in E for sg in (1, -1)]
    length = lcm(*(q.denominator() for q in z))
    scale = QQ(gcd(*(int((t - z0) * length) for t in z))) / length
    R = [ZZ((q - z0) / scale) for q in z]
    assert len(set(R)) == 7
    cubics = []
    z = z0 + scale * v
    l = 2 * a * (z - z0)
    mv = (g[0] - z * z) / l
    for r in E:
        cubics.append(S(r * (n + r) * (mv + r) * (z - z0) ** 2))
    J = S(k * l * l * (2 * k * u(mv) + d * f(mv) + 2 * (mv - n) * (z + a * mv)))
    cubics.append(J)
    idx = [tuple(i for i, t in enumerate(R) if F(t) == 0) for F in cubics]
    assert all(F.degree() == 3 and len(J) == 3 for F, J in zip(cubics, idx))
    eq = list(zip([F[3] for F in cubics], idx))
    U = [-1] + primes([a for a, _ in eq] + [a - b for a, b in choose(R, 2)])
    pp = sorted(set(U) | set(map(int, prime_range(2, 100))))
    r = list(map(int, R))
    allrows = []
    for p in pp:
        lim = [(cq(q, p), J) for q, J in eq]
        OK = {
            b
            for b in localp(r, p)
            if all(reduce(xor, (b[i] for i in J)) == v for v, J in lim)
        }
        if not OK:
            return "local " + str(p)
        D = dims(p)
        loc = matrix(GF(2), [unpack(v, D) + [1] for v in OK])
        M = matrix(GF(2), [unpack([c(q, p)], D) for q in U]).transpose()
        B = block_diagonal_matrix([M] * 7 + [identity_matrix(GF(2), 1)])
        allrows.extend((loc.right_kernel().basis_matrix() * B).rows())
    M = matrix(GF(2), allrows)
    assert M.rank() == M[:, :-1].rank() + 1
    return "inconsistent"


if __name__ == "__main__":
    for T in choose("123456", 3):
        for d in range(1, 7):
            if str(d) in T or any(("".join(T), d) == r[:2] for r in CASE):
                continue
            print("".join(T), d, verify(T, d), flush=True)
