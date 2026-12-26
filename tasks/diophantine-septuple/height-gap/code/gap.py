"""Reconstruct the signed components and certify a lower bound for log10 |n|.
The finite maps and the final supports must first be verified by others/audit.py.
"""

from pathlib import Path
from math import gcd, prod, isqrt
from itertools import product, combinations
import json
from theta import identities, slopes

work = Path(__file__).resolve().parent / "others"
cases = [
    ("S0836", "12356", [3, 7, 11], 111, 5),
    ("S1007", "12456", [3, 5, 13, 29], 98, 5),
    ("S3237", "12356", [3, 41], 149, 5),
]


def solve(s, I, remove, epsilon, beta):
    raw = json.loads((work / (s + "-sieve.json")).read_text())
    lift = json.loads((work / (s + "-lift.json")).read_text())
    U = {int(q): set(z) for q, z in lift["final"].items()}
    orders = {int(q): v for q, v in raw["orders"].items()}
    maps = raw["maps"] + lift["extra"]
    domains = {}
    for p, (_, _, _, _, r, k) in [(int(q), v) for q, v in lift["lines"].items()]:
        line = {((sgn + j * r) % p, (j * k) % p) for j in range(p) for sgn in (1, -1)}
        domains[p] = line
    for p, q, v, w, pairs in maps:
        if p not in domains:
            domains[p] = set(product(range(p), repeat=2))
        d = dict(pairs)
        img = {i for z in U[q] for i in (d[z], -d[z] % p)}
        domains[p] = {c for c in domains[p] if (v * c[0] + w * c[1]) % p in img}
        assert (1, 0) in domains[p]
    small = {p for p, dom in domains.items() if dom == {(1, 0), (p - 1, 0)}}
    links = {(p, q) for p, q, v, w, d in maps if p in small and U[q] == {0} and v % p}
    for p in small:
        if str(p) in lift["lines"] and lift["lines"][str(p)][5] % p:
            assert U[p] == {0}
            links.add((p, p))
    ps = {min(small)}
    qs = set()
    while True:
        c, d = len(ps), len(qs)
        qs |= {q for p, q in links if p in ps}
        ps |= {p for p, q in links if q in qs}
        if (c, d) == (len(ps), len(qs)):
            break
    assert ps == small and set(remove) < ps
    m = prod(ps - set(remove))
    qset = sorted(q for q in qs if gcd(orders[q], m) == 1)
    T = slopes(s, "123456")
    for t, u in combinations(T, 2):
        w = 1 + t * u
        assert (
            w > 0
            and isqrt(w.numerator * w.denominator) ** 2 == w.numerator * w.denominator
        )
    assert max(abs(t.numerator) for t in T) < 10**5 and len(set(T)) == 6 and all(T)
    f, M, L, D = identities(s, I)
    assert M * M * L < 10**188 and D < 10**81
    for q in qset:
        assert f[5] % q and all(t.denominator % q and t.numerator % q for t in T)
        assert (
            len({t.numerator * pow(t.denominator, -1, q) % q for t in T}) == 6 and q > 2
        )
    assert (
        prod(qset) ** 6 > 10 ** (3 * beta) * 2 * M * M * L
        and beta * m * m > 8 * 10**epsilon + 190
    )
    print(s, "vertices", len(ps), len(qs), "moduli", sorted(ps), "discard", remove)
    print("m", m, "coprime primes", len(qset), qset, "product", prod(qset))
    print("lower bound: log10 |n| > 10^" + str(epsilon), flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    for c in cases:
        solve(*c)
