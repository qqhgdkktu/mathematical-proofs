"""Symbolic verification of the ordinary and exceptional jet determinants."""

from sympy import symbols, diff, cancel, Rational

v, r, s = symbols("v r s")


def log_jets(L):
    # Return a^(i)/a at the centre from L=a'/a.
    ds = [1]
    for j in range(4):
        ds.append(cancel(diff(ds[-1], v) + L * ds[-1]))
    return ds


def schwarz(a):
    return cancel(a[3] / a[1] - Rational(3, 2) * (a[2] / a[1]) ** 2)


def jet_det(a, b):
    # Subtract row 1 and eliminate the first two lower product terms.
    return 3 * (a[1] * b[2] - a[2] * b[1]) * (a[1] * b[2] + a[2] * b[1]) - 2 * a[1] * b[
        1
    ] * (a[1] * b[3] - a[3] * b[1])


a = log_jets(-r / (v * v - r * r))
b = log_jets(-s / (v * v - s * s))
assert cancel(schwarz(a) - 3 * r * r / (2 * (v * v - r * r) ** 2)) == 0
assert cancel(schwarz(b) - 3 * s * s / (2 * (v * v - s * s) ** 2)) == 0
W = (
    3
    * r
    * r
    * s
    * s
    * (r * r - s * s)
    * (v**4 - r * r * s * s)
    / ((v * v - r * r) ** 4 * (v * v - s * s) ** 4)
)
assert cancel(jet_det(a, b) - W) == 0
print("ordinary finite determinant", W)
a = log_jets(r / (1 - r * r * v * v))
b = log_jets(s / (1 - s * s * v * v))
assert cancel(jet_det(a, b).subs(v, 0) - 3 * r * r * s * s * (r * r - s * s)) == 0
print("determinant at infinity", 3 * r * r * s * s * (r * r - s * s))
