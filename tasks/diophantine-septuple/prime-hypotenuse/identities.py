"""Polynomial checks for the two branches. Requires SymPy."""

from sympy import Poly, cancel, symbols

if not __debug__:
    raise RuntimeError("Run without -O")
u, v, w, T, z, Z, F = symbols("u v w T z Z F")


def same(x, y):
    # Work in the quotient by w^2-u^2-v^2 over the rational function field.
    num, den = cancel(x - y).as_numer_denom()
    assert (
        Poly(num, w, domain="EX").rem(Poly(w**2 - u**2 - v**2, w, domain="EX")).is_zero
    )
    assert (
        not Poly(den, w, domain="EX")
        .rem(Poly(w**2 - u**2 - v**2, w, domain="EX"))
        .is_zero
    )


def numbers(U, V, C):
    return [
        T + (U + V + C) / 2,
        T + (U - V - C) / 2,
        T + (-U + V - C) / 2,
        T + (-U - V + C) / 2,
    ]


U, V, C = v * w, u * w, u * v
a, b, c, d = symbols("a b c d")
e2 = a * b + a * c + a * d + b * c + b * d + c * d
same((a + b - c - d) ** 2 / 4, (a + b + c + d) ** 2 / 4 - e2 + a * b + c * d)
a, b, c, d = numbers(U, V, C)
for x, y, t, s, A in [(a, b, c, d, U), (a, c, b, d, V), (a, d, b, c, C)]:
    same((x + y - t - s) / 2, A)
    P = (Z + x * y) * (Z + t * s) - Z * A * A
    H = F - T * T + (U * U + V * V + C * C) / 4
    same(P.subs(Z, H), F**2 + C * C * w * w * (T - w * w / 2))
for r, s in [(a * b, 1), (c * d, -1)]:
    same(
        (H + r).subs({F: C * w * z, T: w * w / 2 - z * z}),
        v * w * (u * z + v * w / 2 + s * (v * v / 2 - z * z)),
    )
a, b, c, d = numbers(v * v, u * u, 0)
R = Z + a * d
same(Z + b * c, R + C * C)
for p, L, s in [(a * b, v, 1), (c * d, v, -1), (a * c, u, 1), (b * d, u, -1)]:
    same(Z + p, R + L * L * (w * w / 2 + s * T))
same(R * (R + C * C) - C * C * Z, R * R - C * C * (w**4 / 4 - T * T))
t = symbols("t")
h = w * w * u * u * v * v / (t * t + u * u * v * v)
same(h * (w * w - h), (t * h) ** 2 / (u * v) ** 2)
same(
    t * h * (t * t + u * u * v * v) ** 2, t * (t * t + u * u * v * v) * (w * u * v) ** 2
)
x = u * v * (u + w) * (v + w)
same(x + u**4, u * w * (v + w) * (u + v))
same(x + v**4, v * w * (u + w) * (u + v))
same(x * (x + u**4) * (x + v**4), (u * v * w * (u + w) * (v + w) * (u + v)) ** 2)
print(
    "Regular branch, balanced branch and the order-eight point passed in Q(u,v)[w]/(w^2-u^2-v^2)."
)
