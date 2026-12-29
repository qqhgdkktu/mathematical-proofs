"""Finite experiments for a triangle of regular quadruples. Requires gmpy2."""

if not __debug__:
    raise RuntimeError("Enable assertions")

from collections import Counter, defaultdict
from gmpy2 import mpq as Q
import gmpy2 as g
import itertools, math, sys


def sq(z):
    return z >= 0 and g.is_square(z.numerator) and g.is_square(z.denominator)


def root(z):
    assert sq(z)
    return Q(g.isqrt(z.numerator), g.isqrt(z.denominator))


def norm(V):
    t = tuple(sorted(V))
    return min(t, tuple(-v for v in reversed(t)))


def coeff(F):
    """Integer coefficients of P6(F,x), padding the four-set by zero."""
    e = [g.mpz(1)]
    for v in F:
        num, den = v.numerator, v.denominator
        e.append(0)
        for j in range(len(e) - 1, 0, -1):
            e[j] = e[j] * den + e[j - 1] * num
        e[0] *= den
    if len(F) == 4:
        e.append(0)
    v, w = e[1] - e[5], e[0] - e[4]
    even, odd = sum(e[::2]), sum(e[1::2])
    return (
        w * w - 4 * e[5] * odd,
        2 * v * w - 4 * (e[0] * odd + e[5] * even),
        v * v - 4 * e[0] * even,
    )


def roots(F):
    a, b, c = coeff(F)
    if a:
        d = b * b - 4 * a * c
        assert g.is_square(d)
        return {Q(-b + i * g.isqrt(d), 2 * a) for i in (-1, 1)}
    assert b or c
    return {Q(-c, b)} if b else set()


def C_of(r):
    return 9 * r * (r * r - 1) / (9 * r * r - 1)


def G(A):
    return A - 3 / A


def rot(r):
    return (r + 1) / (1 - 3 * r)


def vi(r):
    return G(3 * r)


def elem(T, U):
    return 8 * (T - U) / (U * U + 12)


def z_of(U):
    return U * (U * U - 36) / (3 * (U * U - 4))


def six(r, A):
    C = C_of(r)
    Z = G(C)
    T = G(A)
    U = 4 * T - 3 * Z
    assert sq(U * U + 12)
    rs = (r, rot(r), rot(rot(r)))
    L = tuple(vi(w) for w in rs)
    assert all(z_of(v) == Z and sq(v * v + 12) for v in L)
    a = A / 2
    b = -3 / (2 * A)
    x, y, z = (elem(T, v) for v in L)
    d = elem(T, U)
    V = (a, b, x, y, z, d)
    assert all(sq(1 + i * j) for i, j in itertools.combinations(V, 2)), V
    assert x + y + z == T and (x + y - z) ** 2 == 4 * (1 + x * y)
    aa, bb, cc = coeff(V[:5])
    assert aa * d * d + bb * d + cc == 0
    return V


def section(t):
    return 3 * (t * t - 1) * (9 * t * t - 1) / (t * t), 6 * (3 * t * t - 1) * (
        3 * t * t + 1
    ) ** 2 / (t * t * t)


def indices(H):
    for den in range(1, H + 1):
        for num in range(1, den):
            if math.gcd(den, num) != 1:
                continue
            r = Q(num, den)
            if r == Q(1, 3):
                continue
            L = tuple(abs(x) for x in (r, rot(r), rot(rot(r))))
            orb = L + tuple(1 / (3 * x) for x in L)
            if min(orb, key=lambda t: (max(t.numerator, t.denominator), t)) == r:
                yield r


def generate(r, L):
    C = C_of(r)
    Z = G(C)
    R = 3 * (C + 3 / C)
    AA = R * R + 96

    def add(P, V):
        if P is None or V is None:
            return P or V
        x, y = P
        X, Y = V
        if x == X and y == -Y:
            return None
        m = (3 * x * x + 2 * AA * x + 2304) / (2 * y) if x == X else (Y - y) / (X - x)
        z = m * m - AA - x - X
        return z, m * (x - z) - y

    S = Q(-48), 48 * R
    assert add(S, S) == (0, 0)
    pts = [section(q) for q in (r, rot(r), rot(rot(r)))]
    assert add(pts[0], add(pts[1], pts[2])) == (Q(-12), -36 * Z)

    def table(P):
        T = {0: None}
        for i in range(1, L + 1):
            t = T[i] = add(P, T[i - 1])
            T[-i] = (t[0], -t[1]) if t else None
        return T

    A1, A2, A3 = map(table, pts)
    seen = set()
    for i in range(L + 1):
        for j in range(-L if i else 0, L + 1):
            P = add(A1[i], A2[j])
            for k in range(-L if i or j else 1, L + 1):
                V = add(P, A3[k])
                for t in range(4):
                    V = add(V, S)
                    if not V:
                        continue
                    x, y = V
                    assert y * y == x * (x * x + AA * x + 2304)
                    if x == -48:
                        continue
                    W = R * (x - 48) / (x + 48)
                    Y = y * (W - R) ** 2 / (48 * R)
                    assert Y * Y == (W * W - R * R) * (W * W - R * R - 192)
                    h = (W + 3 * Z) / 2
                    q = h - 3 * Z
                    if not q:
                        continue
                    D = Y / 4
                    assert D * D == (h * q - 27) * (h * q - 75)
                    for s in (-1, 1):
                        A = (h * q + 45 + s * D) / (8 * q)
                        if not A:
                            continue
                        B = 4 * A - h
                        if not B:
                            continue
                        T = G(A)
                        if T in seen:
                            continue
                        seen.add(T)
                        assert G(B) == 4 * T - 3 * Z
                        if T == Z:
                            continue
                        vals = six(r, A)
                        if not all(vals) or len(set(vals)) < 6:
                            continue
                        yield (i, j, k, (1 + t) % 4, s), vals


def extension(V, stats, full):
    out = set()
    tracks = Counter()
    for F in itertools.combinations(V, 5):
        val = next(x for x in V if x not in F)
        a, b, c = coeff(F)
        assert a * val * val + b * val + c == 0
        if a:
            x = c / (a * val)
            if x and x not in V:
                stats["P6 candidate"] += 1
                if sum(sq(1 + x * t) for t in V) >= 5:
                    stats["P6 near"] += 1
                    out.add(x)
                    tracks[x] += 1
    for F in itertools.combinations(V, 4):
        rem = tuple(x for x in V if x not in F)
        for x in roots(F):
            if x and x not in V:
                stats["R5 candidate"] += 1
                if any(sq(1 + x * y) for y in rem):
                    stats["R5 near"] += 1
                    out.add(x)
                    tracks[x] += 1
    if full:
        for F in itertools.combinations(V, 3):
            a, b, c = F
            center = a + b + c + 2 * a * b * c
            d = 2 * root((1 + a * b) * (1 + a * c) * (1 + b * c))
            for x in (center + d, center - d):
                if x and x not in V:
                    stats["R4 candidate"] += 1
                    if sum(sq(1 + x * y) for y in V if y not in F) >= 2:
                        stats["R4 near"] += 1
                        out.add(x)
                        tracks[x] += 1
        for a, b in itertools.combinations(V, 2):
            d = 2 * root(1 + a * b)
            for x in (a + b + d, a + b - d):
                if x and x not in V:
                    stats["R3 candidate"] += 1
                    if sum(sq(1 + x * y) for y in V if y != a and y != b) >= 3:
                        stats["R3 near"] += 1
                        out.add(x)
                        tracks[x] += 1
    for x in out:
        n = sum(sq(1 + x * y) for y in V)
        assert n in (5, 6)
        if n == 6:
            print("SEPTUPLE", *V, x, flush=True)
        yield norm(V + (x,))


def parse_labels(path, L, S):
    labels = defaultdict(dict)
    for line in open(path):
        n, j, *v = map(int, line.split())
        assert len(v) == n + 2 and j not in labels[n]
        labels[n][j] = tuple(v)

    def words(n, b):
        if not n:
            yield ()
        else:
            for i in range(-b, b + 1):
                for v in words(n - 1, b - abs(i)):
                    yield (i, *v)

    for n, table in labels.items():
        assert sorted(table) == list(range(len(table)))
        truth = {
            (v + (s,))
            for v in words(n + 1, L)
            if sum(v) % 2 and next(q for q in v if q) > 0
            for s in range(-S, S + 1)
        }
        assert set(table.values()) == truth and len(table) == len(truth)
    print("all coefficient tables agree", [(n, len(t)) for n, t in labels.items()])
    return labels


class Row:
    def __init__(self, line):
        a, b, c, S, n, *rest = line.split()
        self.base = a, b, c = tuple(map(Q, (a, b, c)))
        self.n = int(n)
        self.A = a * b + a * c + b * c
        self.k = k = a * b * c
        self.B = k * (a + b + c)
        self.ext = tuple(map(Q, rest[::2]))
        self.gens = (
            [(Q(0), k)] + [(k * x, Q(y)) for x, y in zip(self.ext, rest[1::2])] + [(Q(1), Q(S))]
        )
        assert len(self.gens) == self.n + 2
        for x, y in self.gens:
            assert y * y == (x + a * b) * (x + a * c) * (x + b * c)

    def add(self, P, R):
        if P is None or R is None:
            return P or R
        x, y = P
        X, Y = R
        if x == X and y == -Y:
            return None
        m = (3 * x * x + 2 * self.A * x + self.B) / (2 * y) if x == X else (Y - y) / (X - x)
        z = m * m - self.A - x - X
        return z, m * (x - z) - y

    def value(self, v):
        # Opposite accumulation order to C++.
        total = None
        for q, (x, y) in reversed(tuple(zip(v, self.gens))):
            U = (x, y if q >= 0 else -y)
            for _ in range(abs(q)):
                total = self.add(total, U)
        return total[0] / self.k if total is not None else None

    def exact(self, coords):
        V = self.base + tuple(coords)
        assert all(V) and len(V) == len(set(V))
        return len([1 for x, y in itertools.combinations(V, 2) if sq(1 + x * y)]), norm(V)

    def brute(self, table):
        out = {}
        for i, v in table.items():
            x = self.value(v)
            if x and x not in self.base:
                assert all(sq(1 + x * y) for y in self.base)
                out.setdefault(x, i)
        adj = {i: set() for i in out.values()}
        for (x, i), (y, j) in itertools.combinations(out.items(), 2):
            if sq(1 + x * y):
                adj[i].add(j)
                adj[j].add(i)
        hits = set()
        for i, j in itertools.combinations(adj, 2):
            if i not in adj[j]:
                continue
            H = adj[i] & adj[j]
            for k in H:
                if max(i, j, k) > self.n:
                    hits.add(tuple(sorted((i, j, k))))
            for k, h in itertools.combinations(H, 2):
                hits.add(tuple(sorted((i, j, k, h))))
        return hits, len(out), sum(map(len, adj.values())) // 2


def write(H, L):
    n = 0
    with open("cycles.dat", "w") as f:
        for r in indices(H):
            for idx, V in generate(r, L):
                for B in itertools.combinations(V, 3):
                    a, b, c = B
                    k = a * b * c
                    S = root((1 + a * b) * (1 + a * c) * (1 + b * c))
                    ext = [x for x in V if x not in B]
                    Y = lambda x: abs(k) * root((1 + a * x) * (1 + b * x) * (1 + c * x))
                    print(a, b, c, S, len(ext), *(f"{x} {Y(x)}" for x in ext), file=f)
                    n += 1
    print("H", H, "L", L, "rows", n, "seed sextuples", n // 20)
    assert n == 74760


def audit():
    table = parse_labels("cycles-labels.txt", 3, 2)[3]
    H = {}
    for line in open("cycles-hits.txt"):
        tag, i, *ids = line.split()
        H.setdefault(int(i), set()).add(tuple(map(int, ids)))
    stats = Counter()
    for i, line in enumerate(open("cycles.dat"), 1):
        if i not in H and i not in (1, 11111, 20000):
            continue
        row = Row(line)
        if i in (1, 11111, 20000):
            truth, n, e = row.brute(table)
            assert truth <= H.get(i, set())
            print("rational control", i, "vertices", n, "edges", e)
        for ids in H.get(i, set()):
            V = [row.value(table[k]) for k in ids]
            count, val = row.exact(V)
            stats[len(val), count] += 1
            if len(val) == 7 and count >= 20:
                print("SEPTUPLE" if count == 21 else "near", i, ids, *val, flush=True)
    print("rows", i, "hits", stats)
    assert i == 74760 and not stats
    with open("cycles-orbit.log") as log:
        last = [s.strip() for s in log if s.startswith("rows=")][-1]
    print(last)
    assert last == (
        "rows=74760 raw=17942400 exactAdds=7257740 retained=13356835 "
        "compared=1346035197 edges=11017588 triangles=74760 nonseed=0 near=0 k4=0"
    )


def regular():
    stats = Counter()
    seen = set()
    for r in indices(50):
        stats["parameters"] += 1
        for _, V in generate(r, 2):
            t = norm(V)
            assert t not in seen
            seen.add(t)
            stats["sextuples"] += 1
            for hit in extension(V, stats, True):
                raise AssertionError(hit)
    print(stats)
    assert stats == Counter(
        {
            "parameters": 393,
            "sextuples": 69954,
            "P6 candidate": 419724,
            "R5 candidate": 1888758,
            "R4 candidate": 1888758,
            "R3 candidate": 1888758,
        }
    )


if __name__ == "__main__":
    assert __debug__ and len(sys.argv) == 2
    {"generate": lambda: write(12, 2), "audit": audit, "regular": regular}[sys.argv[1]]()
