"""Brinkmann pp-waves. Exact curvature and geodesic checks with SymPy only."""

from itertools import product

import sympy as sp


def check_equal(actual, expected=0):
    difference = sp.simplify(sp.expand(actual - expected))
    if difference != 0:
        raise AssertionError(f"Nonzero difference: {difference}")


u, v, x, y = q = sp.symbols("u v x y", real=True)
du, dv, dx, dy = velocity = sp.symbols("du dv dx dy", real=True)
accel = sp.symbols("ddu ddv ddx ddy", real=True)
indices = range(4)


def energy(h):
    """Half the squared speed, with components treated as independent variables."""
    return (h * du**2 + dx**2 + dy**2) / 2 - du * dv


def curvature():
    h = sp.Function("H")(u, x, y)
    g = sp.hessian(energy(h), velocity)
    inv = g.inv()
    check_equal(g.det(), -1)

    gamma = {}
    for a, b, c in product(indices, repeat=3):
        gamma[a, b, c] = sum(
            inv[a, d] * (g[d, b].diff(q[c]) + g[d, c].diff(q[b]) - g[b, c].diff(q[d]))
            for d in indices
        ) / 2
        if c == 1:  # The v-coordinate vector is parallel.
            check_equal(gamma[a, b, c])
    check_equal(g[1, 1])

    # Predict the lowered tensor from the transverse Hessian and antisymmetries.
    expected = {}
    for i, j in product((2, 3), repeat=2):
        value = -h.diff(q[i], q[j]) / 2
        expected[0, i, 0, j] = expected[i, 0, j, 0] = value
        expected[i, 0, 0, j] = expected[0, i, j, 0] = -value

    ric = sp.zeros(4)
    for b, c, d in product(indices, repeat=3):
        mixed = sp.zeros(4, 1)
        for a in indices:
            mixed[a] = (
                gamma[a, d, b].diff(q[c]) - gamma[a, c, b].diff(q[d])
                + sum(
                    gamma[a, c, r] * gamma[r, d, b] - gamma[a, d, r] * gamma[r, c, b]
                    for r in indices
                )
            )
        ric[b, d] += mixed[c]
        for a, component in enumerate(g * mixed):
            check_equal(component, expected.get((a, b, c, d), 0))

    lap = h.diff(x, 2) + h.diff(y, 2)
    check_equal(ric[0, 0], -lap / 2)
    for i, j in product(indices, repeat=2):
        if i or j:
            check_equal(ric[i, j])
    check_equal((inv * ric).trace())
    for profile, target in [(x**2 - y**2, 0), (-u * (x**2 + y**2), 2 * u), (0, 0)]:
        check_equal(ric[0, 0].subs(h, profile).doit(), target)
    print("Curvature: 256 lowered entries, Ricci tensor, scalar and parallel null field")


def check_curve(h, t, curve, norm):
    """Compute each Euler-Lagrange residual before inserting the curve."""
    lag = energy(h)
    tangent = [z.diff(t) for z in curve]
    second = [z.diff(t, 2) for z in curve]
    rates = dict(zip(velocity + accel, tangent + second))
    point = dict(zip(q, curve))
    for i in indices:
        momentum = lag.diff(velocity[i])
        total = sum(
            momentum.diff(q[j]) * velocity[j] + momentum.diff(velocity[j]) * accel[j]
            for j in indices
        )
        check_equal((total - lag.diff(q[i])).xreplace(rates).xreplace(point))
    check_equal((2 * lag).xreplace(rates).xreplace(point), norm)


def plane_wave():
    t, a, eps, v0 = sp.symbols("t a eps v0", real=True)
    x0, y0, p, r = sp.symbols("x0 y0 p r", real=True)
    h = a**2 * (x**2 - y**2)
    X = x0 * sp.cosh(a * t) + p * sp.sinh(a * t) / a
    Y = y0 * sp.cos(a * t) + r * sp.sin(a * t) / a
    V = v0 + (X * X.diff(t) + Y * Y.diff(t) - x0 * p - y0 * r - eps * t) / 2
    curve = (t, V, X, Y)
    check_curve(h, t, curve, eps)
    for expr, start in zip((X, Y, X.diff(t), Y.diff(t), V), (x0, y0, p, r, v0)):
        check_equal(expr.subs(t, 0), start)
    # This includes the explicit null ray in the EinsteinPy example.
    demo = {a: 1, x0: 1, y0: 1, p: 0, r: 0, eps: 0, v0: 0}
    check_equal(V.subs(demo), (sp.sinh(2 * t) - sp.sin(2 * t)) / 4)

    flat = (t, v0 + (p**2 + r**2 - eps) * t / 2, x0 + p * t, y0 + r * t)
    for f, target in zip(curve, flat):
        check_equal(sp.limit(f, a, 0), target)
    check_curve(sp.Integer(0), t, flat, eps)

    # The affine parameter cannot be replaced by u if u is constant.
    u0, b = sp.symbols("u0 b", real=True)
    straight = (u0, v0 + b * t, x0 + p * t, y0 + r * t)
    check_curve(sp.Function("H")(u, x, y), t, straight, p**2 + r**2)
    print("Geodesics: all four equations and norm, initial data, flat and constant-u cases")


if __name__ == "__main__":
    print(f"SymPy {sp.__version__}")
    curvature()
    plane_wave()
