"""Complementary anchor pairs. Run with SageMath's Python.

Check the rational-function identities, the degrees of the constant fields,
the two-isogeny formulas and both transfers at all 18 labels for h=13.
The action on rational points in general is proved in the accompanying text.
"""

from itertools import combinations, product

from sage.all import EllipticCurve, NumberField, PolynomialRing, QQ, prod

if not __debug__:
    raise RuntimeError("Enable assertion checks.")

T = (QQ(-55) / 36, QQ(-27) / 20, QQ(5) / 9, QQ(0))


def parameters(a, d, b, c):
    return (b - a) / (b - d), (c - a) / (c - d), (b - d) / (c - d)


def symbolic():
    F = PolynomialRing(QQ, "a,d,b,c,u").fraction_field()
    a, d, b, c, u = F.gens()
    e, f, ell = parameters(a, d, b, c)
    g = (u - a) / (u - d)
    assert ell == (1 - f) / (1 - e)
    assert (a - b) / (a - c) == e * ell / f
    assert (d - b) / (d - c) == ell
    assert (u - b) / (u - c) == ell * (g - e) / (g - f)

    R = PolynomialRing(QQ, "r,s,z,g")
    r, s, z, g = R.fraction_field().gens()
    relation = R((1 - r**2) * z**2 - (1 - s**2))
    assert [n for _, n in relation.factor()] == [1]
    ideal = R.ideal(relation)

    def equal(x, y):
        assert ideal.reduce(x.denominator()) and ideal.reduce(y.denominator())
        assert not ideal.reduce((x - y).numerator())

    def scale(r, s, z):
        return z * (1 + r) / (1 + s)

    def multiplier(r, s, z):
        return z * (z**2 - 1) * (1 - scale(r, s, z)) / (2 * s * (g - s**2))

    t, beta = scale(r, s, z), multiplier(r, s, z)
    assert ideal.reduce(t.numerator()) and ideal.reduce(beta.numerator())
    equal(scale(-r, -s, z), 1 / t)
    equal(scale(r, s, -z), -t)
    equal(multiplier(-r, -s, z) * t, beta)
    D = (1 - r) * (1 + s) * (1 - g)
    equal(t**2 * D, (1 + r) * (1 - s) * (1 - g))
    A, B = 2 * D * (r * s + g), D**2 * (r**2 - g) * (s**2 - g)

    rp, sp, gp = r * z / s, z, z**2 * (g - r**2) / (g - s**2)
    Dp = (1 - rp) * (1 - sp) * (1 - gp)
    Ap, Bp = -2 * Dp * (rp * sp - gp), Dp**2 * (rp**2 - gp) * (sp**2 - gp)
    equal(beta**2, Dp * z**2 * (r - s) / (2 * s * (g - s**2) * D))
    equal(Ap, beta**2 * (-2 * A))
    equal(Bp, beta**4 * (A**2 - 4 * B))
    print("Cross ratios, square multiplier and involution identities verified.")


def isogeny_identities():
    R = PolynomialRing(QQ, "A,B,X,c").fraction_field()
    A, B, X, c = R.gens()

    def curve(a, b, x):
        return x * (x**2 + a * x + b)

    def phi(a, b, x):
        return x + a + b / x, 1 - b / x**2  # x image, y multiplier

    def double(a, b, x):
        q = curve(a, b, x)
        x2 = (x**2 - b) ** 2 / (4 * q)
        return x2, (3 * x**2 + 2 * a * x + b) * (x - x2) / (2 * q) - 1

    U, V = -2 * A, A**2 - 4 * B
    X1, Y1 = phi(A, B, X)
    assert curve(U, V, X1) == curve(A, B, X) * Y1**2
    assert phi(c**2 * A, c**4 * B, c**2 * X) == (c**2 * X1, Y1)
    X2, Y2 = phi(U, V, X1)
    assert (X2 / 4, Y1 * Y2 / 8) == double(A, B, X)
    X1, Y1 = phi(U, V, X)
    X2, Y2 = phi(A, B, X1 / 4)
    assert (X2, Y1 * Y2 / 8) == double(U, V, X)
    print("Degree-two map, scaling, and both doubling compositions verified.")


def constants(e, f, ell):
    # theta = r+s+z. Evaluate the even and odd parts of F(theta-z),
    # F(X) = (X^2-e-f)^2-4ef, using z^2=ell.
    X = PolynomialRing(QQ, "X").gen()
    v = X**2 + ell - e - f
    even, odd = v**2 + 4 * ell * X**2 - 4 * e * f, -4 * X * v
    poly = even**2 - ell * odd**2
    assert poly.degree() == 8 and poly.is_irreducible()
    M = NumberField(poly, "w")
    theta = M.gen()
    z = -even(theta) / odd(theta)
    y = theta - z
    r = (y + (e - f) / y) / 2
    s = y - r
    assert (r**2, s**2, z**2) == (e, f, ell)
    sigma = M.hom([-r - s + z], M)
    tau = M.hom([r + s - z], M)
    assert tuple(map(sigma, (r, s, z))) == (-r, -s, z)
    assert tuple(map(tau, (r, s, z))) == (r, s, -z)
    return M, r, s, z, sigma, tau


def sample(a, d, b, c, roots, u):
    M, r, s, z, sigma, tau = roots
    g, gp = (u - a) / (u - d), (u - b) / (u - c)
    rp, sp = r * z / s, z
    assert (rp**2, sp**2) == ((a - b) / (a - c), (d - b) / (d - c))

    def model(r, s, g):
        D = (1 - r) * (1 - s) * (1 - g)
        A = -2 * D * (r * s - g)
        B = D**2 * (r**2 - g) * (s**2 - g)
        E = EllipticCurve(M, [0, A, 0, B, 0])
        x = D * (r**2 - g) * (1 - s) / (1 - r)
        y = D**2 * (r**2 - g) * (r - s) / (1 - r) ** 2
        return E, E(x, y)

    E, P = model(r, -s, g)
    Ep, Q = model(rp, sp, gp)
    A, B = E.a2(), E.a4()
    U, V = -2 * A, A**2 - 4 * B
    t = z * (1 + r) / (1 + s)
    beta = z * (z**2 - 1) * (1 - t) / (2 * s * (g - s**2))
    assert (Ep.a2(), Ep.a4()) == (beta**2 * U, beta**4 * V)

    def phi(R):
        if not R or not R[0]:
            return Ep(0)
        x, y = R[0], R[1]
        return Ep(beta**2 * (x + A + B / x), beta**3 * y * (1 - B / x**2))

    def dual(R):
        if not R or not R[0]:
            return E(0)
        x, y = R[0] / beta**2, R[1] / beta**3
        return E((x + U + V / x) / 4, y * (1 - V / x**2) / 8)

    def trace(R, automorphism):
        if not R:
            return R
        return R + R.curve()(automorphism(R[0]), automorphism(R[1]))

    def forward(R):
        return trace(phi(R), sigma)

    def backward(R):
        return trace(dual(R), tau)

    assert dual(phi(P)) == 2 * P and phi(dual(Q)) == 2 * Q
    assert backward(forward(P)) == 4 * P and forward(backward(Q)) == 4 * Q
    assert 4 * P and 4 * Q
    for C, D, fn in [(E, Ep, forward), (Ep, E, backward)]:
        assert fn(C(0)) == D(0) and fn(C(0, 0)) == D(0)


def main():
    symbolic()
    isogeny_identities()
    E0 = EllipticCurve(QQ, [0, 601, 0, -4469256, 2857971600])
    P, S = E0(0, 53460), E0(1296, 15876)
    entries = [(13 * P + k * S)[0] / 1485 for k in range(3)]
    for i, j in combinations(range(4), 2):
        a, d = T[i], T[j]
        b, c = [x for x in T if x not in (a, d)]
        vals = parameters(a, d, b, c)
        for bits in product([0, 1], repeat=3):
            if any(bits):
                assert not prod(v**n for v, n in zip(vals, bits)).is_square()
        classes = [(x.numerator() * x.denominator()).squarefree_part() for x in vals]
        roots = constants(*vals)
        for u in entries:
            sample(a, d, b, c, roots, u)
        print(
            f"{i}{j}: square classes {classes}, degree 8, k=0,1,2 checked.", flush=True
        )
    print("At h=13 both transfer compositions give [4] on the marks above zero.")


if __name__ == "__main__":
    main()
