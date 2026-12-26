"""Recheck the rational candidates on the residual full curves and bound the rank from below."""

from rank_extra import a, rows, primes, sqrt, prod, Q, product
from math import isqrt
import ast, sys


def square(z):
    return (
        z >= 0
        and isqrt(z.numerator * z.denominator) ** 2 == z.numerator * z.denominator
    )


def test(s, U):
    T = rows[s]
    I = [t - T[-1] for t in T[:-1]]
    Z = [Q(0)] + [u / (1 + T[-1] * u) for u in U]
    for u in U:
        assert u and sqrt(prod(1 + u * t for t in T))
        assert u in T or not all(square(1 + u * t) for t in T)
    for u in Z:
        assert sqrt(prod(1 + u * t for t in I))
    n = len(Z)
    r = 3
    ker = list(product(range(r), repeat=n))
    flagged = []
    excl = None
    for q in primes(300):
        if any(t.denominator % q == 0 or t.numerator % q == 0 for t in I) or any(
            t.denominator % q == 0 for t in Z
        ):
            continue
        if len({a.red(t, q) for t in I}) != 5:
            continue
        N = a.count(I, q)
        if N % r:
            if not excl:
                excl = q
        else:
            F = a.poly(I, q)
            G = [a.multiple(a.point(I, t, q), N // r, F, q) for t in Z]

            def image(c):
                w = a.O
                for g, i in zip(G, c):
                    if i:
                        w = a.add(w, a.multiple(g, i, F, q), F, q)
                return w

            right = [c for c in ker if image(c) == a.O]
            if len(right) < len(ker):
                flagged.append(q)
            ker = right
        if len(ker) == 1 and excl:
            break
    assert excl
    m = next(j for j in range(n + 1) if r**j == len(ker))
    print(
        s,
        "lower",
        n - m,
        "upper",
        3,
        "torsion test",
        excl,
        "projection primes",
        flagged,
        "residual kernel",
        ker,
        flush=True,
    )


if __name__ == "__main__":
    for l in open("logs/whole.log"):
        L = ast.literal_eval(l.split("extra ")[1].split(" nonzero")[0])
        if L:
            test(l.split()[0], list(map(Q, L)))
