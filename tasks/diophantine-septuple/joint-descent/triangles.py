"""One-sided test for a triple of norms d*k_i^2 modulo fourth powers.
With d=1 the parameter k=1 is the adjoined origin. All arithmetic is exact.
Trial division and enumeration of possible spins are intended for modest factorizations.
"""

from functools import cache
from itertools import permutations, product
from math import gcd
from argparse import ArgumentParser


def xor(a, b):
    return a * b // gcd(a, b) ** 2


@cache
def factors(n):
    if n < 1:
        raise ValueError("the parameters must be positive")
    F = set()
    p = 2
    while p * p <= n:
        if n % p == 0:
            n //= p
            F.add(p)
            if n % p == 0:
                raise ValueError("the parameters must be squarefree")
        p += 1 if p == 2 else 2
    if n > 1:
        F.add(n)
    return frozenset(F)


def chi(x, p):
    return 0 if x % p == 0 else (1 if pow(x, (p - 1) // 2, p) == 1 else -1)


@cache
def spins(k):
    P = factors(k)
    L = [1, 2]
    for p in P:
        if p % 4 == 1:
            L += [p * z for z in L]
    return frozenset(
        z for z in L if all(chi(z, p) == chi(2, p) for p in P if p % 4 == 3)
    )


@cache
def sign_places(k):
    # Section 2 of note.tex. Each witness (q,h,ell) forces S_3 = S_ell when spin=2.
    if k % 2:
        return {}
    P = factors(k // 2)
    result = {}
    for q, h, ell in permutations(sorted(P), 3):
        if q % 24 != 5 or h % 24 not in (7, 17) or ell % 24 != 19:
            continue
        if chi(h, q) != -1 or chi(ell, q) != 1:
            continue
        if all(z % 24 in (1, 23) and chi(z, q) == 1 for z in P - {q, h, ell}):
            result[ell] = (q, h, ell)
    return result


def exclude(K):
    for x, y, z in permutations(K):
        # x labels the edge where both rotations reduce to a real direction.
        if x % 3 != 2:
            continue
        for ell in sorted(sign_places(y).keys() & sign_places(z).keys()):
            if chi(x, ell) != 1:
                continue
            compatible = {
                (a, b, xor(a, b))
                for a, b in product(spins(x), spins(y))
                if xor(a, b) in spins(z)
            }
            if compatible == {(1, 2, 2)}:
                return (x, y, z), sign_places(y)[ell], sign_places(z)[ell]
    return None


def triangle(d, k):
    if len(k) != 3:
        raise ValueError("three k parameters required")
    for x in (d, *k):
        factors(x)
    return exclude(tuple(xor(d, xor(k[i], k[j])) for i, j in [(1, 0), (2, 0), (2, 1)]))


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--d", type=int, default=1)
    p.add_argument("k", type=int, nargs=3)
    a = p.parse_args()
    answer = triangle(a.d, a.k)
    print(
        "EXCLUDED (K1,K2,K3), witnesses (q,h,ell)" if answer else "UNDECIDED",
        answer or "",
    )
