"""Verification of all identities for the regular triangle. SymPy only."""

if not __debug__:
    raise RuntimeError("Enable assertions")

from sympy import symbols, expand, factor, fraction, Poly, cancel, discriminant, rem, resultant

r, w, T, Z, A, B, u, v, R, W, Y, X, a, b, c = symbols("r w T Z A B u v R W Y X a b c")


def zero(y):
    assert cancel(y) == 0, y


def D(t):
    return t * (t * t - 1) * (9 * t * t - 1)


def f(t):
    return 3 * t * t + 1


def g(t):
    return 3 * t**6 + 75 * t**4 - 15 * t * t + 1


def h(t):
    return 243 * t**6 - 405 * t**4 + 225 * t * t + 1


def C(t):
    return 9 * t * (t * t - 1) / (9 * t * t - 1)


def G(t):
    return t - 3 / t


def rot(t):
    return (t + 1) / (1 - 3 * t)


def vi(t):
    return G(3 * t)


def elem(T, U):
    return 8 * (T - U) / (U * U + 12)


def z_of(U):
    return U * (U * U - 36) / (3 * (U * U - 4))


F = w**3 - 3 * Z * w * w - 36 * w + 12 * Z
V = 4 * T - 3 * Z
L = 2 * F.subs(w, T) / (9 * (Z * Z + 12))
RR = f(r) ** 3 / D(r)
zero(discriminant(F, w) - 1296 * (Z * Z + 12) ** 2)
zero(rot(rot(rot(r))) - r)
zero(RR - 3 * (C(r) + 3 / C(r)))
zero(RR * RR - 108 - 9 * G(C(r)) ** 2)
zero(f(r) ** 6 + 192 * D(r) ** 2 - g(r) * h(r))
assert all(Poly(z, r).is_irreducible for z in [f(r), g(r), h(r)])
for t in [r, rot(r), rot(rot(r))]:
    zero(C(t) - C(r))
    zero(z_of(vi(t)) - G(C(r)))
    zero(vi(t) ** 2 + 12 - (3 * t + 1 / t) ** 2)
    x = 3 * (t * t - 1) * (9 * t * t - 1) / (t * t)
    y = 6 * (3 * t * t - 1) * (3 * t * t + 1) ** 2 / (t**3)
    zero(y * y - x * (x * x + (RR * RR + 96) * x + 2304))
print("three sections, divisors, cubic roots verified")
res = resultant(F, (w * w + 12) * X - 8 * (T - w), w)
zero(res - 2304 * (Z * Z + 12) * (X**3 - T * X * X + (T * T / 4 - 1) * X - L))
zero((1 + elem(G(A), w) * A / 2) * (w * w + 12) - (w - 2 * A) ** 2)
zero((1 - elem(G(A), w) * 3 / (2 * A)) * (w * w + 12) - (w + 6 / A) ** 2)
J = (w * w + 12) * (V * V + 12) + 64 * (T - w) * (T - V) - (w * w + (4 * T - 6 * Z) * w - 12) ** 2
print("last three radicands residual", factor(J))
zero(rem(J, F, w))
p = (
    (1 + T * X / 2 - 3 * X**2 / 4)
    * (1 + T * X + (T * T / 4 - 1) * X * X + L * X**3)
    * (1 + elem(T, V) * X)
)
s = Poly(p, X)
zero((s.nth(1) - s.nth(5)) ** 2 - 4 * (1 + s.nth(2) + s.nth(4) + s.nth(6)) * (1 + s.nth(6)))
print("all 15 squares, R4 cycle, Gibbs P6 verified")
X0 = -48 * (W + R) / (W - R)
Y0 = 48 * R * Y / (W - R) ** 2
zero(
    (Y0 * Y0 - X0 * (X0**2 + (R**2 + 96) * X0 + 2304)) * (W - R) ** 4 / (48 * R) ** 2
    - (Y * Y - (W * W - R * R) * (W * W - R * R - 192))
)
H = (W + 3 * Z) / 2
q = H - 3 * Z
zero(((H * q + 45) ** 2 - 192 * H * q) * 16 - (W * W - 9 * Z**2 - 108) * (W * W - 9 * Z**2 - 300))
zero(
    (4 * q * A * A - (H * q + 45) * A + 12 * H)
    - A * (4 * A - H) * (4 * G(A) - G(4 * A - H) - 3 * Z)
)
print("quartic and inverse reconstruction verified")
P = a * T + b
K = (w * w + 12) * (P * P + 12) + 64 * (T - w) * (T - P)
rem1 = Poly(rem(-discriminant(K, T) / 16, F, w), w)
j, k, l = rem1.all_coeffs()
zero(j + l / 4 - 32 * (a - 4) ** 2)
zero(k.subs(a, 4) - 32 * 48 * (b + 3 * Z))
Q = T + c
K = Poly((w * w + 12) * (P * P + 12 * Q * Q) + 64 * (T - w) * (T * Q - P) * Q, T)
e = K.nth(3) / 16
t = (K.nth(2) - e * e) / 16
u, v, z = Poly(rem(K.nth(1) - 2 * e * t, F, w), w).all_coeffs()
zero(u + z / 4 - 32 * (a + c))
zero(v - 32 * (a * a + b))
print("degree-one rigidity verified")
L0, X0, t = symbols("L0 X0 t")
E6 = (16 * t * t + 12) * L0 * L0 + (24 * t**3 + 16 * t) * L0 + (3 * t * t + 1) ** 2
zero(discriminant(E6, L0) + 48 * (t * t + 1) ** 2)
w2 = (T * w + 12) / (w - T)
zero(elem(T, w) - elem(T, w2))
zero((w2 * w2 + 12) - (w * w + 12) * (T * T + 12) / (w - T) ** 2)
print("inverse alternatives and positive leading coefficient verified")

# Compare with rStation 120 v2, Sections 3 and 6. The hash identifies
# the published m/mr176/orth_F1.txt. Compute its first line independently.
import hashlib

k, t = symbols("k t")
N = t * (t * t - 1) * (t * t - 9)
TT = G(-k)
ZZ = G(C(1 / t))
VV = 4 * TT - 3 * ZZ
F1 = cancel((k * N) ** 2 * (VV**2 + 12))
num = -8 * k * N * (3 * k * (1 - t * t) + t**3 - 9 * t) * (k * t**3 - 9 * k * t + 9 * t * t - 9)
zero(elem(TT, VV) * F1 - num)
print("regenerated R120 F1 line SHA-256", hashlib.sha256(str(F1).encode()).hexdigest())
m = (3 - k * k) / (2 * k)
ell = (3 - t * t) / (2 * t)
sigma = 1 + (-6 - 2 * m - 2 * ell * (m - 1)) / (ell**2 + 3)
diff = (m - 1) + ell * (sigma - 1)
old = [(m - sigma + diff) / 2, (m - sigma - diff) / 2, m + sigma]
xx = [elem(TT, vi(u0)) for u0 in (1 / t, rot(1 / t), rot(rot(1 / t)))]
for entry in old:
    assert any(cancel(entry - u0) == 0 for u0 in xx)
print("R120 chart and sixth entry verified")

# Coefficient of x^2 in P6 for the triangle quintuple.
p = (1 + t * X - 3 * X**2 / 4) * (1 + 2 * t * X + (t * t - 1) * X**2 + L0 * X**3)
e = Poly(p, X)
zero(16 * ((1 - e.nth(4)) ** 2 - 4 * e.nth(5) * (e.nth(1) + e.nth(3) + e.nth(5))) - E6)
print("sixth-entry leading coefficient verified")
