"""Recompute the dimensions on the small census and the proposed template."""

from sage.all import EllipticCurve, gcd, pari
from sage.version import version

from descent import dims, models


def verify(m, n):
    check = dims(m, n, indices=(0, 1, 2, 3))
    ret = []
    for _, a, b in models(m, n):
        E = EllipticCurve([0, -a - b, 0, a * b, 0])
        ret.append(int(E.selmer_rank(algorithm="pari")))
    assert ret == check, (m, n, ret, check)


if __name__ == "__main__":
    pari("default(nbthreads,1)")
    print(version)
    count = 0
    for m in range(2, 23):
        for n in range(1, m):
            if m * m + n * n <= 500 and gcd(m, n) == 1 and (m + n) % 2:
                verify(m, n)
                count += 1
    assert count == 80
    print(count, "primitive triples, four 2-Selmer dimensions per triple matched")
    verify(99, 34)
    print("Template (99,34) matched")
    for idx, point in [
        (1, (322752000, 7922234971200)),
        (2, (199388280, 2299139824800)),
    ]:
        _, a, b = models(99, 34)[idx]
        E = EllipticCurve([0, -a - b, 0, a * b, 0])
        assert E(point).has_infinite_order() and E.rank_bound(algorithm="pari") == 1
    print("Both signed curves at (99,34) have rank one.")
