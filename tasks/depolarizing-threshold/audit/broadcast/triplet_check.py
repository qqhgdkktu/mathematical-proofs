"""Exact arithmetic for the triplet broadcast endpoint and its isometry.
Run python -B triplet_check.py."""

import sympy as s

t = s.symbols("t")
P = 31 * t**4 - 22 * t**3 + 29 * t**2 - 28 * t + 6
q = 3 * (1 - t) / 4
h = (1 - t * t) / 4
U = s.cancel((t - h) / (1 - 2 * h))
V = s.cancel((t * t - h) / (1 - 2 * h))
w = 4 * U / 3
assert (
    s.cancel(
        s.Rational(4, 5) * w * (1 - w)
        - (V - 7 * w / 20) ** 2
        + 4 * P / (25 * (1 + t * t) ** 2)
    )
    == 0
)
lo = s.Rational(6759, 10000)
hi = s.Rational(6760, 10000)
assert P.subs(t, lo) < 0 < P.subs(t, hi)
assert U.subs(t, lo) > s.Rational(74, 100) and V.subs(t, lo) > s.Rational(43, 100)
assert w.subs(t, hi) < 1
wl = w.subs(t, lo)
assert 16 * (2 * wl - 1) ** 2 > 45 * wl * (1 - wl) * (4 + s.Rational(7, 15)) ** 2
for i in range(60):
    mid = (lo + hi) / 2
    if P.subs(t, mid) > 0:
        hi = mid
    else:
        lo = mid
print("t lower and upper", lo.evalf(24), hi.evalf(24))
print("q lower and upper", q.subs(t, hi).evalf(24), q.subs(t, lo).evalf(24))

kron = s.kronecker_product
I = s.eye(3)
plus, zero, minus = [I[:, i] for i in range(3)]
Jz = s.diag(1, 0, -1)
Q = 3 * Jz**2 - 2 * I
Jm = s.sqrt(2) * (zero * plus.T + minus * zero.T)


def three(A):
    return kron(A, I, I) + kron(I, A, I) + kron(I, I, A)


W0 = kron((kron(plus, minus) + kron(minus, plus) - kron(zero, zero)) / s.sqrt(3), I)
a = kron(plus, plus)
b = (kron(plus, zero) + kron(zero, plus)) / s.sqrt(2)
c = (kron(plus, minus) + kron(minus, plus) + 2 * kron(zero, zero)) / s.sqrt(6)
v = (
    s.sqrt(s.Rational(3, 5)) * kron(a, minus)
    - s.sqrt(s.Rational(3, 10)) * kron(b, zero)
    + s.sqrt(s.Rational(1, 10)) * kron(c, plus)
)
W2 = s.Matrix.hstack(v, three(Jm) * v / s.sqrt(2), three(Jm) ** 2 * v / 2)
for W in (W0, W2):
    assert W.T * W == I
    for A in (Jm, Jm.T, Jz):
        assert s.simplify(three(A) * W - W * A) == s.zeros(27, 3)
assert W0.T * W2 == s.zeros(3)
a, b = s.symbols("a b", real=True)
out = (a * W2 + b * W0) * plus
for mat, ans in ((Jz, 3 * a * a / 4), (Q, 7 * a * a / 20 + 2 * a * b / s.sqrt(5))):
    for M in (kron(mat, I, I), kron(I, mat, I)):
        assert s.simplify((out.T * M * out)[0] - ans) == 0
print("PASS exact embeddings, moments, polynomial, signs")
