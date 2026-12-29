"""Standard-library direct point, roots, regularity and Gibbs checks."""

if not __debug__:
    raise RuntimeError("Enable assertions")

from fractions import Fraction as Q
import math, itertools


def rt(z):
    assert z >= 0
    q = Q(math.isqrt(z.numerator), math.isqrt(z.denominator))
    assert q * q == z
    return q


def reg(A):
    if len(A) == 3:
        a, b, c = A
        return (a + b - c) ** 2 == 4 * (1 + a * b)
    if len(A) == 4:
        a, b, c, d = A
        return (a + b - c - d) ** 2 == 4 * (1 + a * b) * (1 + c * d)
    if len(A) == 5:
        a, b, c, d, e = A
        return (a * b * c * d * e + 2 * a * b * c + a + b + c - d - e) ** 2 == 4 * (1 + a * b) * (
            1 + a * c
        ) * (1 + b * c) * (1 + d * e)
    raise ValueError


def order_three(A):
    x, y, z = A
    U, V, W = 1 + x * y, 1 + x * z, 1 + y * z
    return (U * V + V * W + W * U) ** 2 == 4 * U * V * W * (U + V + W)


def G(u):
    return u - 3 / u


def rho(r):
    return (r + 1) / (1 - 3 * r)


r = Q(1, 9)
A = Q(-60, 37)
C = 9 * r * (r * r - 1) / (9 * r * r - 1)
Z = G(C)
R = 3 * (C + 3 / C)
T = G(A)
V = 4 * T - 3 * Z
B = (V + rt(V * V + 12)) / 2
assert G(B) == V
H = 4 * A - B
q = H - 3 * Z
W = 2 * H - 3 * Z
Y = 4 * (8 * q * A - H * q - 45)
assert Y * Y == (W * W - R * R) * (W * W - R * R - 192)
X = -48 * (W + R) / (W - R)
y = 48 * R * Y / (W - R) ** 2
assert y * y == X * (X * X + (R * R + 96) * X + 2304)
L = [G(3 * t) for t in (r, rho(r), rho(rho(r)))] + [V]
six = (A / 2, -3 / (2 * A), *(8 * (T - t) / (t * t + 12) for t in L))
assert all(six) and len(set(six)) == 6
print("r A B E(X,y)", r, A, B, X, y)
print("six", *six)
for i, j in itertools.combinations(range(6), 2):
    print(i + 1, j + 1, rt(1 + six[i] * six[j]))
sig = []
for k in (3, 4, 5):
    sig.append(
        [
            "".join(str(i + 1) for i in I)
            for I in itertools.combinations(range(6), k)
            if reg([six[i] for i in I])
        ]
    )
assert sig == [["345"], ["1234", "1235", "1245"], []]
assert not any(map(order_three, itertools.combinations(six, 3)))
e = [sum(math.prod(U) for U in itertools.combinations(six, k)) for k in range(7)]
assert (e[1] - e[5]) ** 2 == 4 * (1 + e[2] + e[4] + e[6]) * (1 + e[6])
print("R3 R4 R5", sig, "Gibbs, no order-three triple")

# Distinguish the two generic Gibbs roots at this specialization.
w = L[0]
w2 = (T * w + 12) / (w - T)
assert (w, w2) == (Q(-26, 3), Q(-454, 403))
assert 8 * (T - w2) / (w2 * w2 + 12) == six[2]
Z2 = w2 * (w2 * w2 - 36) / (3 * (w2 * w2 - 4))
V2 = 4 * T - 3 * Z2
assert six[-1] == Q(-219336, 222605)
assert 8 * (T - V2) / (V2 * V2 + 12) == Q(-9521123812200, 19365938833201)

# The C_3748 example of rStation 200, as given in rStation 226, Section 1.
r, A, B = Q(1, 2), Q(-48, 241), Q(964, 15)
Z = G(9 * r * (r * r - 1) / (9 * r * r - 1))
T = G(A)
assert G(B) == 4 * T - 3 * Z
values = [G(3 * t) for t in (r, rho(r), rho(rho(r)))] + [G(B)]
example = {A / 2, -3 / (2 * A), *(8 * (T - w) / (w * w + 12) for w in values)}
assert example == {
    Q(2418, 241),
    Q(241, 32),
    Q(20585, 7712),
    Q(16665, 7712),
    Q(-24, 241),
    Q(-34385880, 360202441),
}
print("two sixth roots and C_3748 example verified")
