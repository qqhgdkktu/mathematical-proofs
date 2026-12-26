from sage.all import *
from itertools import combinations as choose, product as prodtuples
from functools import reduce
from operator import xor
from random import Random
from math import gcd, lcm

A = list(
    map(
        QQ,
        "0 -80993/266500 -63545625/272489444 17917/25740 14432/14625 3276/2255 1089759500/480464127".split(),
    )
)
CASE = [
    ("135", 2, 0, "01235", 7, 17, 3),
    ("135", 4, 0, "02356", 7, 59, 16),
    ("234", 1, 5, "01346", 7, 47, 40),
    ("235", 1, 4, "01235", 6, 71, 24),
    ("245", 1, 3, "01234", 7, 101, 24),
    ("345", 1, 2, "03456", 7, 53, 12),
]


def get(data):
    T, d, x, I, j, p, mult = data
    d = A[d]
    x = A[x]
    y = QQ(-171988) / 263835
    T = [A[int(i)] for i in T]
    assert all((1 + u * v).is_square() for u, v in choose(T + [d, x, y], 2))
    k = prod(T)
    s = sum(T)
    E = [u * v for u, v in choose(T, 2)]
    h = sum(E)
    n = 1 + sum(sqrt((1 + u) * (1 + v)) for u, v in choose(E, 2))

    def UVW(m, n):
        # Sum and product of secant abscissae via polynomial identities
        U = (m - n) ** 2
        f = lambda v: prod(v + r for r in E)
        H = f(m) + f(n) - (h + m + n) * U
        num = H * H - 4 * f(m) * f(n)
        W = num // U if m not in QQ else num / U
        assert W * U == num
        return U, 2 * H, W

    S = QQ["x"]
    v = S.gen()
    # m uniquely determined by the two points and fixed n
    u0, v0, w0 = UVW(k * x, k * y)
    assert v0 == w0 + u0
    u, f, w = UVW(v, n)
    Z = (f - k * (x + y) * u).gcd(w - k * k * x * y * u)
    assert Z.degree() == 1
    m = -Z[0] / Z[1]
    assert len(set(T + [d, x, y])) == 6
    assert u(m) and f(m) == k * (x + y) * u(m) and w(m) == k * k * x * y * u(m)
    g = k * k * u + k * d * f + d * d * w
    a = k + n * d
    z0 = g[1] / (2 * a)
    assert g[2] == a * a and g[0] != z0 * z0
    z = [z0] + [a * r + sg * sqrt(g(-r)) for r in E for sg in (1, -1)]
    length = lcm(*(q.denominator() for q in z))
    scale = QQ(gcd(*(int((t - z0) * length) for t in z))) / length
    R = [ZZ((q - z0) / scale) for q in z]
    ts = [(sg * sqrt(g(m)) - a * m - z0) / scale for sg in (1, -1)]
    assert len(set(R)) == 7 and ts[0] != ts[1]
    K = prod(ts)
    assert K == prod(R[1:3]) == prod(R[3:5]) == prod(R[5:7]) and K != 0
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
    assert all(F(t) and F(t).is_square() for F in cubics for t in ts)
    assert all(not ((ts[0] - r) / (ts[1] - r)).is_square() for r in R)
    assert mv(K / v) == mv and (z + a * mv)(K / v) == -(z + a * mv)
    for i in range(1, 7):
        r = R[i]
        q = R[i + 1 if i % 2 else i - 1]
        assert ((K / v - r) / (ts[0] - r)) == ((v - q) / (ts[1] - q)) * (ts[1] / v)
    L = [1 / (ts[0] - r) for r in R] + [QQ(0)]
    return (
        R,
        list(zip([F[3] for F in cubics], idx)),
        ts,
        L,
        [L[int(i)] - L[j] for i in I],
    )


def log_cert(data, L, B):
    T, d, x, I, j, p, m = data
    K = GF(p)
    Z = Zmod(p * p)
    S = Z["x"]
    v = S.gen()
    assert all(i.valuation(p) == 0 for i in L[:-1] + B)
    assert len(set(map(K, B))) == 5 and len(set(map(K, L))) == 8
    assert [x for x in K if all((1 + x * K(i)).is_square() for i in L)] == [0]
    assert any(not K(i / L[0]).is_square() for i in L)
    f = prod(1 + Z(i) * v for i in B)
    y = S(1)
    for e in range(1, m):
        y += ((f - y * y)[e] / Z(2)) * v**e
    assert (f - y * y).truncate(m) == 0
    a = (m + 2) // 2
    b = (m - 3) // 2
    # solve kernel after eliminating A of degree <=a, normalize B coefficient of highest degree
    mat = matrix(
        Z, m - a - 1, b + 1, [y[t - i] for t in range(a + 1, m) for i in range(b + 1)]
    )
    assert mat.ncols() == mat.nrows() + 1 and mat[:, :b].det().is_unit()
    bs = list(mat[:, :b].inverse() * (-mat.column(b))) + [Z(1)]
    V = S(bs)
    U = -(y * V).truncate(a + 1)
    assert (U + y * V).truncate(m) == 0
    D = U**2 - f * V**2
    assert D.degree() == m + 2 and D[m] % p != 0 and D[m + 2].is_unit()
    roots = [-1 / Z(i) for i in B if U(-1 / Z(i)) % p == 0]
    assert len(roots) == 2
    vals = [U(r) / V(r) for r in roots]
    H = [ZZ(r * s / f.derivative()(r)) for r, s in zip(roots, vals)]
    h = sum(H) // p % p
    assert h and all(a % p == 0 for a in H)
    print(
        "log",
        p,
        m,
        sorted([ZZ(i) % p for i in roots]),
        h,
        "A=",
        U.list(),
        "B=",
        V.list(),
        flush=True,
    )


if __name__ == "__main__":
    for data in CASE:
        print(data)
        R, eq, ts, L, B = get(data)
        print(R, ts, eq[-1][-1])
        log_cert(data, L, B)
