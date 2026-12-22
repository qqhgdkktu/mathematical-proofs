"""Finite witness check for the residue restrictions on all rational candidates of S3892."""

from elliptic import G, P, R, T, add, mul, val, vp, step, period, primes
from itertools import product
from fractions import Fraction as Q
import json
from pathlib import Path
from math import prod
from arithmetic import disc, dE

D = Path(__file__).resolve().parent
S = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 59, 103)
working = (47, 53, 61, 67, 71, 79, 83, 89, 97)


def order():
    # In the old E-model X_old=X+972; P_old descends to H.
    H = (-972, 53460)
    assert G == add(H, add(mul(P, 2, 0), R, 0), 0)
    assert all(y * y == x * (x - 128) * (x + 3645) for x, y in (G, H, P, R))
    assert (
        len({add(mul(P, j, 0), mul(R, i, 0), 0) for i in range(2) for j in range(6)})
        == 12
    )
    assert mul(P, 6, 0) == mul(R, 2, 0) == None


def check():
    order()
    lifts = json.loads((D / "lifts.json").read_text())
    seed = [17, 23, 41, 73, 103, 199, 211]
    qs = set(primes(7500))

    def test_prime(q, r, M):
        assert q in qs and dE % q and 1680 % q and all(t.denominator % q for t in T)
        assert period(q) == r and M % r == 0

    M = 12
    choices = set(product(range(M), range(6), range(2)))
    from elliptic import test, point

    for q in seed:
        test_prime(q, period(q), M)
        choices = {
            (m, j, i)
            for m, j, i in choices
            if test(
                add(
                    add(mul(point(G, q), m, q), mul(point(P, q), j, q), q),
                    mul(point(R, q), i, q),
                    q,
                ),
                q,
            )
        }
    assert choices == {(0, 1, 0), (0, 5, 0)}
    print("Seed", sorted(choices), "modulo", M)
    for l, w in lifts:
        assert l in qs | {2, 3, 5, 7, 11}
        for q, r in w:
            test_prime(q, r, M * l)
        assert not step(M * l, {(i * M, 1) for i in range(1, l)}, w)
        M *= l
    print(
        "Lift steps",
        len(lifts),
        "auxiliary tests",
        sum(len(w) for l, w in lifts),
        "M",
        M,
    )
    n = disc * dE * 43680 * 641641029120 * 1680 * 70560
    for l in S:
        assert n % l == 0
        while n % l == 0:
            n //= l
    assert n == 1
    for l in sorted(S + working):
        if l in working:
            assert disc * dE % l
        for r in range(1, 151):
            if M % r:
                continue
            x, y = mul(G, r, 0)
            if val(x, l) >= 0:
                continue
            assert 3 * val(x, l) == 2 * val(y, l)
            d = -val(x, l) // 2 + vp(M // r, l)
            b = min(val(2 * P[1], l) + d, 2 * d) - val(1680, l)
            assert b >= {2: 9, 3: 7, 5: 4, 7: 5}.get(l, 2)
            assert b + val(43680, l) > val(2 * 641641029120, l)
            assert b + val(1680, l) > val(2 * 70560, l)
            assert b + min(val(t, l) for t in T[:2] + T[3:]) >= 0
            print(l, r, d, b)
            break
        else:
            raise ArithmeticError(l)


if __name__ == "__main__":
    assert __debug__
    check()
