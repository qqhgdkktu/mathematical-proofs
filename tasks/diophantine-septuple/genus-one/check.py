"""Polynomial checks over QQ, including the zero-pair and fixed-point cases."""

import sympy as sp

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def same(left, right):
    assert sp.cancel(left - right) == 0, (left, right)


t, A, B, C = sp.symbols("t A B C")
F = 1 + C * t + B * t**2 + A * t**3
same(t**4 * F.subs(t, -1 / t) - F, (t**2 + 1) * (t**2 - (A + C) * t - 1))

alpha, gamma = sp.symbols("alpha gamma", nonzero=True)
beta = -1 / alpha
w = t - alpha
delta = alpha - gamma
k = (alpha - beta) * delta
f = (t - alpha) * (t - beta) * (t - gamma)
# Duplication from the slope on the monic model.
dup = f.diff(t) ** 2 / (4 * f) + alpha + beta + gamma - 2 * t
same(dup - alpha, (w * w - k) ** 2 / (4 * f))
Q = (w * w - k) ** 2 + 4 * k / alpha * (w + alpha) * w * (w + delta)
same(1 + t * (alpha + k / (dup - alpha)), alpha * (t - beta) * Q / (w * w - k) ** 2)
x = sp.Symbol("x")
q = sp.Poly(Q.subs(t, x + alpha), x)
same(q.nth(3), 4 * k / alpha)
same(q.nth(1), 4 * k * delta)
same(q.nth(0), k * k)
same(Q.subs(t, gamma), (delta**2 - k) ** 2)
print("Quartic, duplication, translation and coefficient comparison OK")

b, c = sp.symbols("b c", nonzero=True)
a = (b + c) / (1 - b * c)
al, be, ga = -1 / a, -1 / b, -1 / c
factor = (al - be) * (al - ga)
same(factor, 1 + al**2)
M = al + factor / (t - al)
same(M.subs(t, sp.I), -sp.I)
same(M.diff(t).subs(t, sp.I), -(1 - sp.I * a) / (1 + sp.I * a))
same(
    (1 + sp.I * a) * (1 + sp.I * b) * (1 + sp.I * c), (1 - b * c) * (1 + sp.I * a) ** 2
)
same((1 + a * b) * (1 - b * c), 1 + b * b)
print("Complex conjugation identities OK")

a, b, c = sp.Rational(-55, 36), sp.Rational(-27, 20), sp.Rational(5, 9)
assert all(sp.sqrt(1 + v).is_Rational for v in (a * b, a * c, b * c))
assert (a * b * c, a * b + a * c + b * c, a + b + c) == (
    sp.Rational(55, 48),
    sp.Rational(601, 1296),
    sp.Rational(-209, 90),
)
f = (t + 2673) * (t - 972) * (t - 1100)
same(53460**2 * (1 + a * t / 1485) * (1 + b * t / 1485) * (1 + c * t / 1485), f)
x0, y0 = sp.Integer(1296), sp.Integer(15876)
same(x0 / 1485, 1 / (a * b * c))
slope = f.diff(t).subs(t, x0) / (2 * y0)
same(f - (y0 + slope * (t - x0)) ** 2, (t - x0) ** 3)
print("Example: three pair squares, change of coordinates, flex at S, slope", slope)
