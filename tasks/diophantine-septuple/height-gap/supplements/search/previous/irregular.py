"""Look for a sixth and seventh entry without imposing a regularity equation.
Use the 18 five-sets saved by off_surface.py.  Requires gmpy2.
"""

from hybrid import Q, Counter, sys, json, combinations, sq, radical, allowed
from pathlib import Path


def points(base, fifth, limit):
    a, b, c, d = base
    l, m, n = a - d, b - d, c - d
    t = l * m * n
    r, s, u = l * m, l * n, m * n
    A, B = r + s + u, t * (l + m + n)

    def point(z):
        if 1 + d * z == 0:
            return None
        x = t * z / (1 + d * z)
        return x, radical((x + r) * (x + s) * (x + u))

    def plus(P, R):
        if P is None:
            return R
        if R is None:
            return P
        x, y = P
        X, Y = R
        if x == X and y == -Y:
            return None
        h = (3 * x * x + 2 * A * x + B) / (2 * y) if x == X else (Y - y) / (X - x)
        z = h * h - A - x - X
        return z, h * (x - z) - y

    def table(P):
        w = {0: None}
        for j in range(1, limit + 1):
            w[j] = plus(w[j - 1], P)
            w[-j] = (w[j][0], -w[j][1]) if w[j] is not None else None
        return w

    P, U = table(point(0)), table(point(fifth))
    for i in range(limit + 1):
        for j in range(i - limit, limit - i + 1):
            if not (i or j > 0):
                continue
            R = plus(P[i], U[j])
            for T in (None, (-r, 0), (-s, 0), (-u, 0)):
                W = plus(R, T)
                if W is None:
                    yield -1 / d
                elif t != d * W[0]:
                    yield W[0] / (t - d * W[0])


def main(limit):
    sets = [
        tuple(map(Q, json.loads(line[6:])))
        for line in Path("off.log").read_text().splitlines()
        if line.startswith("IRREG ")
    ]
    assert len(set(sets)) == len(sets) == 18
    stats = Counter()
    for no, F in enumerate(sets):
        new = set()
        for i, z in enumerate(F):
            base = F[:i] + F[i + 1 :]
            seen = set()
            for x in points(base, z, limit):
                stats["images"] += 1
                if not x or x in F or x in seen:
                    continue
                seen.add(x)
                stats["tested_per_base"] += 1
                if not allowed(x, base):
                    continue
                stats["four"] += 1
                if sq(1 + z * x):
                    new.add(x)
        if new:
            print("extensions", no + 1, sorted(map(str, new)), flush=True)
        for x, y in combinations(new, 2):
            if sq(1 + x * y):
                print("SEVEN", list(map(str, F + (x, y))), flush=True)
                stats["seven"] += 1
        stats["six"] += len(new)
    print(limit, dict(stats))


if __name__ == "__main__":
    main(int(sys.argv[1]))
