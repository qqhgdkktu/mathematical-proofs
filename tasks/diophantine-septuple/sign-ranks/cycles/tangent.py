"""Reproduce the polynomial identities and finite checks for tangent triples."""

if not __debug__:
    raise RuntimeError("Enable assertions")

import sympy as s


def eq(x, y):
    assert s.cancel(x - y) == 0


u, v, z = s.symbols("u v z")
A = u * (1 - v) + v
B = u * v * (2 - v)
C = u * v * v
f = -u * u * v**4 + 4 * u * v**3 + 6 * u * v * v + 8 * u * v + 4 * u + 4 * v + 3
eq(f, 3 + 4 * A + 6 * B + 12 * C + 4 * A * C - B * B)
eq(s.discriminant(f, u), 16 * (v + 1) ** 4 * (v * v + 1))
V = 2 * z / (1 - z * z)
W = (1 + z * z) / (1 - z * z)
U = (1 - z) * (1 + 3 * z) * (1 + z) ** 2 / (4 * z**4)
eq((2 * V**3 + 3 * V**2 + 4 * V + 2 + 2 * (V + 1) ** 2 * W) / V**4, U)
eq(f.subs({v: V, u: U}), 0)
eq(U * (1 - V) ** 2 - 4 * V, (1 - 3 * z) * (z * z - 2 * z - 1) ** 2 / (4 * z**4 * (1 + z)))
eq((9 * z) ** 2 * (1 - z * z) * (1 - 9 * z * z), 9 * z * z * (9 * z * z - 1) * (9 * z * z - 9))
x = s.symbols("x")
F = x * (x - 1) * (x - 9)
X = x - 10 + 9 / x
eq(F * (1 - 9 / x**2) ** 2, X * (X + 4) * (X + 16))
eq((X + 20 + 64 / X) / 4, s.diff(F, x) ** 2 / (4 * F) + 10 - 2 * x)
eq((1 - 9 / x**2) * (1 - 64 / X**2) / 8, s.diff(F, x) / (2 * F) * (x - (X + 20 + 64 / X) / 4) - 1)
for p in (5, 7):
    points = 1 + sum((j * j - i * (i - 1) * (i - 9)) % p == 0 for i in range(p) for j in range(p))
    print("F mod", p, points)
    assert points == 8

f = u**2 * v**4 - 2 * u**2 * v**2 - 4 * u * v**3 - 8 * u * v**2 - 4 * u * v - 2 * u - 1
eq(f, (1 + v) ** 2 * u * (u * (1 - v) ** 2 - 4 * v) - (1 + u) ** 2)
eq(s.discriminant(f, u), 4 * (v + 1) ** 4 * (4 * v * v + 1))
V = z / (1 - z * z)
U = (1 - z * z) * (1 + z) ** 2 / (z * z * (2 * z * z - 1))
eq((2 * V * (V + 1) ** 2 + 1 + (V + 1) ** 2 * W) / (V**2 * (V**2 - 2)), U)
eq(f.subs({v: V, u: U}), 0)
eq(U + 1, (z * z - z - 1) ** 2 / (z * z * (2 * z * z - 1)))
k, J, q = s.symbols("k J q")
g = lambda t: t * (t * t + J * t + k * k)
eq(2 * (g(q) + g(k)) / (q - k) ** 2 - 2 * (J + q + 2 * k), 4 * k * (J + 2 * k) * q / (q - k) ** 2)
K = 1 + v
eq((1 + 2 * v) / v**2 * (1 - v) - 2 * v + 2 * K, K / v**2)
eq((1 + 2 * v) + (q - v) * (K * K / q - v), 2 * K - v * (q - K) ** 2 / q)
print("polynomial checks OK")
