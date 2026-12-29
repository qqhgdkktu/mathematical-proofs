"""Finite witness and elementary rank bounds for the regular three-cycle curve."""

if not __debug__:
    raise RuntimeError("Enable assertions")

from fractions import Fraction as Q
import itertools, math


def prime(p):
    return p >= 2 and all(p % d for d in range(2, math.isqrt(p) + 1))


def D(t):
    return t * (t * t - 1) * (9 * t * t - 1)


def f(t):
    return 3 * t * t + 1


def g(t):
    return 3 * t**6 + 75 * t**4 - 15 * t * t + 1


def h(t):
    return 243 * t**6 - 405 * t**4 + 225 * t * t + 1


def labels(t):
    return -1, 2, 3, t, t - 1, t + 1, 3 * t - 1, 3 * t + 1


def screen():
    cand = set(range(256))
    cuts = []
    for p in range(5, 400):
        if not prime(p):
            continue
        for t in range(p):
            if (f(t) * g(t) * h(t)) % p or D(t) % p == 0:
                continue
            bits = sum(
                1 << j for j, z in enumerate(labels(t)) if pow(z % p, (p - 1) // 2, p) == p - 1
            )
            keep = {d for d in cand if bin(d & bits).count("1") % 2 == 0}
            if len(keep) < len(cand):
                print(
                    "finite",
                    p,
                    t,
                    bits,
                    "size",
                    len(keep),
                    ["fgh"[i] for i, y in enumerate((f, g, h)) if y(t) % p == 0],
                )
                fs = [F for F in (f, g, h) if F(t) % p == 0]
                assert len(fs) == 1
                F = fs[0]
                assert (F(t + p) - F(t)) // p % p != 0
                cuts.append((p, t, bits))
                cand = keep
    assert cuts == [(7, 3, 141), (7, 4, 181), (13, 2, 202), (31, 2, 37), (31, 4, 213)]
    assert len(cand) == 8
    for t in (Q(0), Q(1, 3)):
        print("dual at", t, *[F(t) for F in (f, g, h)])
    assert [F(Q(0)) for F in (f, g, h)] == [1, 1, 1]
    assert [F(Q(1, 3)) for F in (f, g, h)] == [Q(4, 3), Q(64, 243), Q(64, 3)]
    print("survivors", sorted(cand))
    for k in sorted(cand):
        print(
            k,
            [
                x
                for i, x in enumerate(("-1", "2", "3", "t", "t-1", "t+1", "3t-1", "3t+1"))
                if (k >> i) & 1
            ],
        )


def rot(t):
    return (t + 1) / (1 - 3 * t)


def point(t):
    return 3 * (t * t - 1) * (9 * t * t - 1) / (t * t), 6 * (3 * t * t - 1) * (
        3 * t * t + 1
    ) ** 2 / (t * t * t)


def independence(ell=3):
    r = Q(1, 9)
    R = f(r) ** 3 / D(r)
    A = R * R + 96
    F = [point(t) for t in (r, rot(r), rot(rot(r)))]
    assert all(y * y == x * (x * x + A * x + 2304) for x, y in F)
    print("at r", r, "A", A, "sections", F)
    candidates = set(itertools.product(range(ell), repeat=3))
    orders = {}
    masks = []
    for p in range(5, 400):
        if (
            not prime(p)
            or A.denominator % p == 0
            or any(v.denominator % p == 0 for P in F for v in P)
        ):
            continue

        def red(v):
            return v.numerator * pow(v.denominator, -1, p) % p

        a = red(A)
        if (a * a - 4 * 2304) % p == 0:
            continue
        n = 1 + sum((1 + pow(x * (x * x + a * x + 2304), (p - 1) // 2, p)) % p for x in range(p))
        if p in (11, 23):
            orders[p] = n
            print("good reduction", p, "has order", n)
        for e in {11: (0, 6), 13: (0, 3)}.get(p, ()):
            assert e * (e * e + a * e + 2304) % p == 0
            values = [(red(x) - e) % p for x, y in F] + [(-48 - e) % p]
            assert all(values)
            row = tuple(int(pow(x, (p - 1) // 2, p) == p - 1) for x in values)
            print("class at", p, e, row)
            masks.append(sum(x << j for j, x in enumerate(row)))
        if n % ell or n % (ell * ell) == 0:
            continue

        def add(P, Q):
            if not P or not Q:
                return P or Q
            x, y = P
            X, Y = Q
            if x == X and (y + Y) % p == 0:
                return None
            m = (
                (3 * x * x + 2 * a * x + 2304) * pow(2 * y, -1, p)
                if x == X
                else (Y - y) * pow(X - x, -1, p)
            ) % p
            t = (m * m - a - x - X) % p
            return t, (m * (x - t) - y) % p

        def mul(P, z):
            V = None
            while z:
                if z & 1:
                    V = add(V, P)
                P = add(P, P)
                z //= 2
            return V

        row = [mul((red(X), red(Y)), n // ell) for X, Y in F]
        assert all(not mul(P, ell) for P in row)
        keep = {
            m
            for m in candidates
            if not add(add(mul(row[0], m[0]), mul(row[1], m[1])), mul(row[2], m[2]))
        }
        if len(keep) < len(candidates):
            print("reduction", p, n, row, "survivors", len(keep))
            candidates = keep
        if len(candidates) == 1:
            break
    assert candidates == {(0, 0, 0)}
    assert orders == {11: 16, 23: 28}
    assert masks == [15, 5, 6, 7]
    assert all(any(bin(t & m).count("1") % 2 for m in masks) for t in range(1, 16))


if __name__ == "__main__":
    screen()
    independence()
