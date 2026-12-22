"""Mumford arithmetic modulo p and p^2 on v^2 = product(1+d_i*u).

The translated divisor calculation adapts M. Aharodni's directions.py
(unbounded/genus2). The sieve uses addition of a branch point separately.
All polynomials are arrays of coefficients in increasing order.
"""
from math import gcd


class ExceptionalChart(Exception):
    """Retry with another translating divisor when a denominator is not a unit."""


def plus(a, b, scale=1):
    out = list(a) + [0] * max(0, len(b) - len(a))
    for j, t in enumerate(b):
        out[j] += scale * t
    return out


def times(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def divide(h, U, m):
    """Quotient and remainder by a monic polynomial. Low coefficients first."""
    assert U[-1] == 1
    n = len(U) - 1
    h = list(h) + [0] * max(0, n - len(h))
    q = [0] * (len(h) - n)
    for i in reversed(range(len(q))):
        q[i] = h[n + i] % m
        for j in range(n):
            h[i + j] -= U[j] * q[i]
    return q, [z % m for z in h[:n]]


def rem(h, U, m):
    return divide(h, U, m)[1]


def unit(x, m):
    if gcd(x, m) != 1:
        raise ExceptionalChart
    return pow(x, -1, m)


def ratio(num, den, U, m):
    """Divide by a unit of (Z/m)[u]/U, with U a monic quadratic."""
    b, a, _ = U
    r, s = rem(den, U, m)
    c = unit(r * r - a * r * s + b * s * s, m)
    inv = [(r - a * s) * c, -s * c]
    assert rem(times(inv, den), U, m) == [1, 0]
    return rem(times(num, inv), U, m)


class Model:
    def __init__(self, f, p, m):
        self.p = p
        self.m = m
        self.f = [t % m for t in f]
        assert gcd(f[5], m) == 1

    def verify(self, U, V):
        assert len(U) <= 3 and U[-1] == 1 and len(V) == 2
        assert not any(V[len(U) - 1 :])
        assert not any(rem(plus(self.f, times(V, V), -1), U, self.m))
        return U, V

    def reflect(self, D):
        U, V = D
        return U, [(-t) % self.m for t in V]

    def reduce(self, G, W):
        # The two residual intersection points of v=W with v^2=f.
        q, r = divide(plus(self.f, times(W, W), -1), G, self.m)
        assert not any(r) and len(q) == 3
        c = unit(q[-1], self.m)
        U = [c * t % self.m for t in q]
        V = rem([-x for x in W], U, self.m)
        return self.verify(U, V)

    def increment(self, D):
        # Add [(0,1)-infinity]. A common point at (0,-1) cancels
        # on the special fibre. A double point at (0,1) uses interpolation.
        U, V = D
        m, p = self.m, self.p
        if U[0] % p:
            c = (1 - V[0]) * unit(U[0], m) % m
        elif (1 + V[0]) % p:
            q, r = divide(plus(self.f, times(V, V), -1), U, m)
            assert not any(r)
            c = q[0] * unit(1 + V[0], m) % m
        else:
            if m != p:
                raise ExceptionalChart
            assert not U[0] and V[0] == p - 1
            L = U[1:]
            return self.verify(L, (rem(V, L, m) + [0, 0])[:2])
        W = [t % m for t in plus(V, U, c)]
        assert W[0] == 1
        G = [0] + U
        if len(G) <= 3:
            return self.verify(G, W)
        return self.reduce(G, W)

    def branch(self, D, w):
        """Add [(w,0)-infinity] in the finite field."""
        p = self.p
        assert p == self.m
        U, V = D
        a = rem(U, [-w, 1], p)[0]
        if not a:
            # The same ramification point occurs twice and cancels.
            L, r = divide(U, [-w, 1], p)
            assert not any(r) and not any(rem(V, [-w, 1], p))
            return self.verify(L, (rem(V, L, p) + [0, 0])[:2])
        h = -(V[0] + V[1] * w) * unit(a, p) % p
        H = [x % p for x in plus(V, U, h)]
        G = [x % p for x in times(U, [-w, 1])]
        assert not any(rem(H, [-w, 1], p))
        return self.verify(G, H) if len(G) <= 3 else self.reduce(G, H)

    def twice(self, D):
        U, V = D
        q, r = divide(plus(self.f, times(V, V), -1), U, self.m)
        assert not any(r)
        H = ratio(q, [2 * x for x in V], U, self.m)
        return self.reduce(times(U, U), plus(V, times(H, U)))

    def combine(self, D, E):
        U, V = D
        L, T = E
        H = ratio(plus(T, V, -1), U, L, self.m)
        return self.reduce(times(U, L), plus(V, times(H, U)))

    def shifted(self, D, n):
        # Invariant X = D + k*D0, with k the processed binary prefix.
        other = self.reflect(D)
        shifts = [other, self.increment(other)]
        X = self.increment(D)
        for digit in bin(n)[3:]:
            X = self.combine(self.twice(X), shifts[int(digit)])
        return X

    def translations(self):
        p, m = self.p, self.m
        for a in range(p):
            for b in range(1, p):
                # Include nonsplit separable quadratics.
                if (a * a - 4 * b) % p == 0:
                    continue
                U = [b, a, 1]
                e, h = rem(self.f, U, p)
                for s in range(p):
                    if s:
                        ts = [(h + a * s * s) * pow(2 * s, -1, p) % p]
                    elif h:
                        continue
                    else:
                        ts = [t for t in range(1, p) if (t * t - e) % p == 0]
                    for t in ts:
                        if (t * t - b * s * s - e) % p:
                            continue
                        V = [t, s]
                        try:
                            delta = ratio(
                                plus(self.f, times(V, V), -1), [2 * t, 2 * s], U, m
                            )
                        except ExceptionalChart:
                            continue
                        lift = [x % m for x in plus(V, delta)]
                        yield self.verify(U, lift)

    def direction(self, D, E):
        U, V = D
        L, T = E
        p = self.p
        assert all((u - v) % p == 0 for u, v in zip(U + V, L + T))
        assert (U[1] ** 2 - 4 * U[0]) % p
        h = [(a - b) // p for a, b in zip(L, U)]
        z = ratio(h, V, U, p)
        # Sum the root displacements against du/v and u du/v.
        return (-z[1] % p, -rem([0] + z, U, p)[1] % p)


def tangent(f, p, n):
    """First direction of nD at p, with an auxiliary divisor witness."""
    assert n > 0
    M = Model(f, p, p * p)
    for Z in M.translations():
        try:
            E = M.shifted(Z, n)
            return M.direction(Z, E), Z, E
        except ExceptionalChart:
            continue
    raise ArithmeticError("No suitable translate")
