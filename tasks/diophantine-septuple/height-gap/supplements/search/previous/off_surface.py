"""Generate new five-element cores from two extensions of the same four.
Usage: python3 off_surface.py /path/to/236.zip. Requires hybrid.py, gmpy2.
"""

from hybrid import (
    Q,
    zipfile,
    hashlib,
    Counter,
    sys,
    json,
    combinations,
    sq,
    signature,
    coeff,
    radical,
    complete,
)
import gzip
from collections import defaultdict


def source(path):
    with zipfile.ZipFile(path) as ar:
        a = ar.read("published_baseline.json.gz")
        b = ar.read("paper36_v6_witnesses.json")
    assert (
        hashlib.sha256(a).hexdigest()
        == "f601b8f121e6323e80349829bb6dd3f0c55ec38e84d7338f30f83353c6f1cce3"
    )
    assert (
        hashlib.sha256(b).hexdigest()
        == "01545d4ce1784c286a0a078cd8536491bb6ca8473ff4547a99f15af292c255c9"
    )
    old, new = json.loads(gzip.decompress(a)), json.loads(b)
    rows = old["baseline_almost_septuples"] + [
        r["entries"] for r in new["new_almost_septuples"]
    ]
    six = {signature(tuple(map(Q, t))) for t in old["baseline_published_sextuples"]}
    for category in ("new_exact_000_sextuples", "new_p6_rq0_sextuples"):
        six.update(signature(tuple(map(Q, t["entries"]))) for t in new[category])
    for t in rows:
        V = tuple(map(Q, t))
        ((x, y),) = [(x, y) for x, y in combinations(V, 2) if not sq(1 + x * y)]
        six.update(signature(tuple(z for z in V if z != d)) for d in (x, y))
    assert len(six) == 4727
    return six


def orbit4(base, v, w):
    a, b, c, d = base
    if -1 / d in (v, w):
        return
    l, m, n = a - d, b - d, c - d
    t = l * m * n
    r, s, u = l * m, l * n, m * n
    A = r + s + u
    B = t * (l + m + n)

    def point(z):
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
        M = (3 * x * x + 2 * A * x + B) / (2 * y) if x == X else (Y - y) / (X - x)
        z = M * M - A - x - X
        return z, M * (x - z) - y

    P, U, V = point(0), point(v), point(w)

    def negate(P):
        return None if P is None else (P[0], -P[1])

    def orbit():
        for R in (P, U, V):
            double = plus(R, R)
            yield plus(double, R)
            for S in (P, U, V):
                if S != R:
                    yield plus(double, S)
                    yield plus(double, negate(S))
        for R in (P, plus(P, plus(P, P))):
            for T in (U, negate(U)):
                for S in (V, negate(V)):
                    yield plus(plus(R, T), S)

    for pt in orbit():
        if pt is None:
            yield -1 / d
        elif t != d * pt[0]:
            yield pt[0] / (t - d * pt[0])


def digest(F):
    return hashlib.sha256(",".join(map(str, F)).encode()).digest()


def run(path):
    bank = source(path)
    known = defaultdict(set)
    sources = defaultdict(set)
    for six in sorted(bank):
        assert (
            len(set(six)) == 6
            and all(six)
            and all(sq(1 + a * b) for a, b in combinations(six, 2))
        )
        for F in combinations(six, 5):
            (x,) = set(six) - set(F)
            G = signature(F)
            known[G].add(x if G == F else -x)
        for B in combinations(six, 4):
            G = signature(B)
            if tuple(-x for x in reversed(G)) == G:
                continue
            sources[G].update(v if G == B else -v for v in six if v not in B)
    assert len(known) == 28247
    print(
        "seeds", len(bank), "cores", len(known), "quadruples", len(sources), flush=True
    )
    stats = Counter()
    seen = set()
    found = set()
    maxheight = 0
    original = frozenset(known)
    for B, ext in sorted(sources.items()):
        if not coeff(B)[2]:
            continue
        if any((a + b - c) ** 2 == 4 * (1 + a * b) for a, b, c in combinations(B, 3)):
            continue
        for v, w in combinations(sorted(ext), 2):
            stats["pencils"] += 1
            for z in orbit4(B, v, w):
                stats["outputs"] += 1
                if not z or z in B:
                    continue
                F = signature(B + (z,))
                if F in original:
                    continue
                key = digest(F)
                if key in seen:
                    continue
                seen.add(key)
                if not all(sq(1 + z * x) for x in B):
                    stats["failed_edge_check"] += 1
                    continue
                stats["new_valid"] += 1
                if any(
                    (a + b - z) ** 2 == 4 * (1 + a * b) for a, b in combinations(B, 2)
                ):
                    continue
                if any(not coeff(C + (z,))[2] for C in combinations(B, 3)):
                    continue
                if not coeff(F)[2]:
                    continue
                stats["no_R3_R4_R5"] += 1
                print("IRREG", json.dumps(list(map(str, F))), flush=True)
                maxheight = max(
                    maxheight, max(max(abs(y.numerator), y.denominator) for y in F)
                )
                P, U = complete(F)
                stats["P6"] += len(P)
                stats["R5"] += len(U)
                for x in P | U:
                    six = signature(F + (x,))
                    if six in found:
                        continue
                    assert six not in bank
                    found.add(six)
                    print("SIX", list(map(str, six)), flush=True)
                    for H in combinations(six, 5):
                        (a,) = set(six) - set(H)
                        G = signature(H)
                        a = a if H == G else -a
                        for b in known.get(G, ()):
                            if a == b:
                                continue
                            new = signature(G + (a, b))
                            score = sum(sq(1 + j * k) for j, k in combinations(new, 2))
                            assert score in (20, 21)
                            stats[str(score)] += 1
                            print("JOIN", score, list(map(str, new)), flush=True)
                        known[G].add(a)
        if stats["pencils"] and stats["pencils"] % 10000 == 0:
            print(dict(stats), flush=True)
    print(
        "totals",
        dict(stats),
        "added sixes",
        len(found),
        "max retained height bits",
        int(maxheight).bit_length(),
    )


if __name__ == "__main__":
    run(sys.argv[1])
