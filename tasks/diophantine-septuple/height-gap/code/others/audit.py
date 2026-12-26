"""Recompute all finite-map witnesses and replay the proof in a different elimination order.
Requires verify.py first for reduction orders and rank bounds. Uses p253's Cantor group law.
"""

from lift import *
from math import isqrt
from directions import Model, ExceptionalChart, times
from rank_extra import sqrt


def prime(q):
    return q > 2 and all(q % i for i in range(2, isqrt(q) + 1))


def alternate_log(S, t, p, N):
    # Independently use 2N instead of N and the second working auxiliary translate.
    m = p * p
    f = [1]
    y = sqrt(prod(1 + t * h for h in S))
    assert a.red(y, p)
    for h in S:
        f = times(f, [1, a.red(h / (1 + t * h), m)])
    model = Model(f, p, m)
    seen = 0
    for Z in model.translations():
        try:
            W = model.shifted(Z, 2 * N)
            u, v = model.direction(Z, W)
        except ExceptionalChart:
            continue
        seen += 1
        if seen == 2:
            return a.red(u / (2 * y), p), a.red((t * u + v) / (2 * y), p)
    assert False


def check(s, I):
    T = rows[s]
    S = [T[int(i) - 1] for i in I]
    t = next(t for t in T if t not in S)
    raw = json.load(open(work / (s + "-sieve.json")))
    lift = json.load(open(work / (s + "-lift.json")))
    orders = {int(q): N for q, N in raw["orders"].items()}
    assert len(orders) == len(raw["raw"]) == len(raw["final"])
    U = {}
    roots = {}
    for q in orders:
        assert prime(q) and all(t.numerator * t.denominator % q for t in T)
        coeff = [a.red(t, q) for t in T]
        assert len(set(coeff)) == 6
        vals = {k * k % q for k in range(q)}
        good = set(range(q))
        for z in coeff:
            good &= {((k - 1) * pow(z, -1, q)) % q for k in vals}
        if len({pow(z, (q - 1) // 2, q) for z in coeff}) == 1:
            good.add(None)
        assert good == set(raw["raw"][str(q)])
        U[q] = good
    count = 0

    def validate(pp, q, v, w, pairs):
        nonlocal count
        p = pp
        N = orders[q]
        assert prime(p) and p != q and N % p == 0 and N % (p * p)
        F = a.poly(S, q)

        def proj(H):
            return a.multiple(H, N // p, F, q)

        A = proj(a.point(S, Q(0), q))
        B = proj(a.point(S, t, q))
        G = A if A != a.O else B
        assert G != a.O and a.multiple(G, p, F, q) == a.O
        # Independently test each claimed residue by binary multiplication.
        assert a.multiple(G, v, F, q) == A and a.multiple(G, w, F, q) == B
        assert len(dict(pairs)) == len(pairs)
        if q not in roots:
            roots[q] = {k * k % q: k for k in range(q // 2 + 1)}
        for u, i in pairs:
            count += 1
            if u is None:
                assert i == 0
                continue
            y = roots[q][prod(1 + u * a.red(h, q) for h in S) % q]
            P = proj(([(-u) % q, 1], [y]))
            target = a.multiple(G, i, F, q)
            assert P == target or P == (target[0], [(-z) % q for z in target[1]])
        return v, w, dict(pairs)

    maps = {(p, q): validate(p, q, v, w, d) for p, q, v, w, d in raw["maps"]}
    assert len(maps) == len(raw["maps"])
    domains = {}
    for p, q in maps:
        if p in domains:
            continue
        L = [(v, w) for (ell, h), (v, w, d) in maps.items() if ell == p]
        assert any(n % p and h != p for h, n in orders.items())
        assert any((v * y - w * x) % p for v, w in L for x, y in L)
        domains[p] = set(product(range(p), repeat=2))

    def propagate():
        while True:
            change = False
            for (p, q), (v, w, d) in reversed(list(maps.items())):
                assert U[q] <= d.keys()
                img = {(v * h + w * k) % p for h, k in domains[p]}
                surv = {z for z in U[q] if d[z] in img or -d[z] % p in img}
                if surv != U[q]:
                    change = True
                    U[q] = surv
                img = {i for z in surv for i in (d[z], -d[z] % p)}
                dom = {c for c in domains[p] if (v * c[0] + w * c[1]) % p in img}
                if dom != domains[p]:
                    change = True
                    domains[p] = dom
                assert (1, 0) in dom and 0 in surv
            if not change:
                break

    propagate()
    assert U == {int(q): set(z) for q, z in raw["final"].items()}
    base = [q for q, z in U.items() if z == {0}]
    lines = {int(q): l for q, l in lift["lines"].items()}
    extra = {(p, q): validate(p, q, v, w, d) for p, q, v, w, d in lift["extra"]}
    assert len(extra) == len(lift["extra"]) and not extra.keys() & maps.keys()
    done = set()
    while len(done) < len(lines) or extra:
        changed = False
        for p, (aa, b, c, d, r, k) in reversed(list(lines.items())):
            if p in done or U[p] != {0}:
                continue
            N = orders[p]
            assert N % p and (aa * d - b * c) % p
            assert alternate_log(S, Q(0), p, N) == (aa, b)
            assert alternate_log(S, t, p, N) == (c, d)
            assert (aa * r + c * k) % p == N % p and (b * r + d * k) % p == 0
            L = {((1 + r * j) % p, k * j % p) for j in range(p)}
            L |= {(-x % p, -y % p) for x, y in L}
            domains[p] = domains.get(p, L) & L
            changed = True
            done.add(p)
        for (p, q), (v, w, d) in list(extra.items()):
            if p in done and U[q] <= d.keys():
                maps[p, q] = extra.pop((p, q))
                changed = True
        assert changed
        propagate()
    assert U == {int(q): set(z) for q, z in lift["final"].items()}
    qs = sorted(q for q in U if U[q] == {0})
    squares = []
    for p, (_, _, _, _, r, k) in lines.items():
        digits = {j for j in range(p) if ((1 + j * r) % p, j * k % p) in domains[p]}
        assert digits == set(lift["digits"][str(p)])
        if digits == {0}:
            squares.append(p)
    assert qs == lift["forced"] and sorted(squares) == lift["squares"]
    P = prod(qs) * prod(squares)
    assert P == int(lift["bound"])
    lb = {"S0836": 339 * 10**329, "S1007": 263 * 10**342, "S3237": 112 * 10**405}
    old = {"S0836": 221 * 10**222, "S1007": 922 * 10**256, "S3237": 134 * 10**277}
    assert prod(base) > old[s] and P > lb[s]
    print(
        s,
        len(base),
        "base",
        len(qs),
        "forced",
        len(squares),
        "squares",
        len(lines),
        "lines",
        len(maps),
        "maps",
        count,
        "residues checked",
        len(str(P)),
        "digits",
        P,
        flush=True,
    )


if __name__ == "__main__":
    assert __debug__
    for s, I in cases:
        if len(sys.argv) < 3 or s in sys.argv[2:]:
            check(s, I)
