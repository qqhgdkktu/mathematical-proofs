"""Finite projective Mordell-Weil sieve at odd primes on one rank-two Jacobian."""

from scan import *
from rank_extra import a, primes
from itertools import product


def run(s, I, B):
    T = rows[s]
    S = [T[int(i) - 1] for i in I]
    t = next(t for t in T if t not in S)
    f = prod(u.denominator * (u.denominator + u.numerator * x) for u in S)
    U = {}
    maps = {}
    basis = {}
    orders = {}
    for q in primes(B + 1):
        if (
            q < 5
            or any((t.numerator * t.denominator) % q == 0 for t in T)
            or len({a.red(t, q) for t in T}) < 6
        ):
            continue
        sq = {i * i % q: i for i in range(q)}
        ts = [a.red(t, q) for t in T]
        U[q] = {u for u in range(q) if all((t * u + 1) % q in sq for t in ts)}
        if len(set(t in sq for t in ts)) == 1:
            U[q].add(None)
        N = int(p.hyperellcharpoly(p.Mod(1, q) * f).subst("x", 1))
        orders[q] = N
        if q < 130:
            assert N == a.count(S, q)
        F = a.poly(S, q)
        for r in [3] + primes(int(sys.argv[3]) if len(sys.argv) > 3 else 62):
            if r == 2 or r == q or N % r or N % (r * r) == 0:
                continue

            def proj(P):
                return a.multiple(P, N // r, F, q)

            A = proj(a.point(S, Q(0), q))
            C = proj(a.point(S, t, q))
            G = A if A != a.O else C
            if G == a.O:
                continue
            m = {}
            D = a.O
            for i in range(r):
                m[a.cls(D)] = i
                D = a.add(D, G, F, q)
            assert D == a.O and len(m) == r
            v, w = m[a.cls(A)], m[a.cls(C)]

            def val(u):
                if u == None:
                    return 0
                y = sq[prod(1 + a.red(t, q) * u for t in S) % q]
                return m[a.cls(proj(([(-u) % q, 1], [y])))]

            d = {z: val(z) for z in U[q]}
            assert d[0] in {v, (-v) % r}
            maps[r, q] = v, w, d
            basis.setdefault(r, []).append((q, v, w))
    domains = {}
    for r, L in basis.items():
        if not any(n % r and q != r for q, n in orders.items()):
            continue
        if not any((v * e - w * d) % r for q, v, w in L for k, d, e in L):
            continue
        domains[r] = set(product(range(r), repeat=2))
    raw = {q: set(z) for q, z in U.items()}
    for i in range(100):
        changes = 0
        for (r, q), (v, w, d) in maps.items():
            if r not in domains:
                continue
            img = {j for z in U[q] for j in (d[z], -d[z] % r)}
            n = len(domains[r])
            domains[r] = {c for c in domains[r] if (v * c[0] + w * c[1]) % r in img}
            changes += n - len(domains[r])
            assert (1, 0) in domains[r]
            img = {(v * h + w * k) % r for h, k in domains[r]}
            n = len(U[q])
            U[q] = {z for z in U[q] if d[z] in img}
            changes += n - len(U[q])
            assert 0 in U[q]
        if not changes:
            break
    print(
        s,
        I,
        "bound",
        B,
        "primes",
        len(U),
        "active",
        sorted((r, len(D)) for r, D in domains.items()),
        "iterations",
        i + 1,
        flush=True,
    )
    for name, V in [("raw", raw), ("sieved", U)]:
        qs = [q for q, z in V.items() if z == {0}]
        print(name, len(qs), qs, prod(qs), flush=True)
    json.dump(
        dict(
            orders=orders,
            raw={q: list(v) for q, v in raw.items()},
            final={q: list(v) for q, v in U.items()},
            maps=[
                [r, q, v, w, list(d.items())]
                for (r, q), (v, w, d) in maps.items()
                if r in domains
            ],
        ),
        open(out / (s + "-sieve.json"), "w"),
    )


out = Path(__file__).resolve().parent
if __name__ == "__main__":
    for s, I in [("S0836", "12356"), ("S1007", "12456"), ("S3237", "12356")]:
        if len(sys.argv) < 5 or s in sys.argv[4:]:
            run(s, I, int(sys.argv[2]))
