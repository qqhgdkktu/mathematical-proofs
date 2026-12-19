"""Logarithms mod q^2 independently of Flynn's forms, via a translated Cantor ladder."""

from itertools import combinations
from math import prod

from arithmetic import entries, prime, red


class Retry(Exception):
    """The chosen translate leaves a generic affine chart."""


def order(rs, q):
    # The character of a nonzero element of F_(q^2) is that of its norm.
    chi = [0] + [1 if pow(x, (q - 1) // 2, q) == 1 else -1 for x in range(1, q)]
    d = chi.index(-1)
    n1 = q + 1 + sum(chi[prod(x - r for r in rs) % q] for x in range(q))
    n2 = (
        q * q
        + 1
        + sum(
            chi[prod((x - r) ** 2 - d * y * y for r in rs) % q]
            for x in range(q)
            for y in range(q)
        )
    )
    return (n1 * n1 + n2) // 2 - q


def logarithms(h, j, q, *, input_points=entries):
    t, other = input_points(h, j)
    m = q * q
    c = red(prod(t), m)
    rs = [red(-c / a, m) for a in t]
    assert prime(q) and c % q and len({r % q for r in rs}) == 5
    n = order(rs, q)
    assert n % q

    # Lists of coefficients start at degree zero. All inversions are of units.
    def inv(a):
        if not a % q:
            raise Retry
        return pow(a, -1, m)

    def clean(a):
        a = [x % m for x in a]
        while a and not a[-1]:
            a.pop()
        return a

    def add(a, b, k=1):
        a = a + [0] * max(0, len(b) - len(a))
        for i, x in enumerate(b):
            a[i] += k * x
        return clean(a)

    def scale(a, k):
        return clean([k * x for x in a])

    def mul(a, b):
        r = [0] * (len(a) + len(b))
        for i, x in enumerate(a):
            for index, y in enumerate(b):
                r[i + index] += x * y
        return clean(r)

    def ev(a, x):
        return sum(u * pow(x, i, m) for i, u in enumerate(a)) % m

    def div(a, b):
        assert b[-1] == 1
        z = [0] * max(0, len(a) - len(b) + 1)
        while len(a) >= len(b):
            k = len(a) - len(b)
            z[k] = a[-1]
            a = add(a, [0] * k + b, -a[-1])
        return clean(z), a

    def mod(a, b):
        return div(a, b)[1]

    def exact(a, b):
        u, r = div(a, b)
        assert not r
        return u

    def inverse(a, u):
        # Invert the multiplication matrix modulo a monic quadratic.
        assert len(u) == 3
        v = mod(a, u) + [0, 0]
        r, s = v[:2]
        det = r * (r - u[1] * s) + u[0] * s * s
        return scale([r - u[1] * s, -s], inv(det))

    f = [1]
    for r in rs:
        f = mul(f, [-r, 1])

    def compose(A, B):
        u, v = A
        U, V = B
        assert len(U) == 3
        if A == B:
            k = mod(mul(exact(add(f, mul(v, v), -1), u), inverse(scale(v, 2), u)), u)
        else:
            k = mod(mul(add(V, v, -1), inverse(u, U)), U)
        s = add(v, mul(u, k))
        w = exact(add(f, mul(s, s), -1), mul(u, U))
        if len(w) != 3:
            raise Retry
        w = scale(w, inv(w[-1]))
        z = mod(scale(s, -1), w)
        assert not mod(add(f, mul(z, z), -1), w)
        return w, z

    def lift(x, y):
        e = ev(f, x) - y * y
        assert e % q == 0
        return (y + e * inv(2 * y)) % m

    def point(x):
        w = x * c % m
        # The smaller residue for the original ordinate y fixes the sign.
        y = next(r for r in range(1, q) if ((r * c * c) ** 2 - ev(f, w)) % q == 0)
        return ([(-w) % m, 1], [lift(w, y * c * c)])

    pts = []
    for a in range(q):
        for b in range(1, q):
            if (b * b - ev(f, a)) % q == 0:
                pts.append((a, lift(a, b)))
                break

    def log(D):
        for (r, y), (s, z) in combinations(pts, 2):
            slope = (y - z) * inv(r - s) % m
            U = mul([-r, 1], [-s, 1])
            V = clean([y - r * slope, slope])
            R = (U, V)
            try:
                neg = (U, scale(V, -1))
                offset = [neg, compose(D, neg)]
                # Invariant T = R + [current binary prefix]D.
                T = R
                for bit in bin(n)[2:]:
                    T = compose(compose(T, T), offset[int(bit)])
                u, v = T
                assert not any(a % q for a in add(U, u, -1) + add(V, v, -1))
                dr = (-ev(u, r) * inv(r - s)) % m
                ds = (-ev(u, s) * inv(s - r)) % m
                assert dr % q == ds % q == 0
                a = dr // q * inv(y * n)
                b = ds // q * inv(z * n)
                return c * (a + b) % q, (r * a + s * b) % q
            except Retry:
                continue
        raise ArithmeticError((h, j, q, "no usable translate"))

    return n, log(point(0)), log(point(red(other, m)))


def run():
    print("h j q order a c b d determinant")
    for h in range(3, 16, 2):
        for j in range(3):
            q = (
                71
                if h == 15
                else 89
                if h == 7
                else 107
                if h == 13
                else 67
                if (h, j) == (11, 2)
                else 83
            )
            n, (a, c), (b, d) = logarithms(h, j, q)
            det = (a * d - b * c) % q
            print(h, j, q, n, a, c, b, d, det, flush=True)
            assert det


if __name__ == "__main__":
    run()
