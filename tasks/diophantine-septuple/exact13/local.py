"""Local square classes and the first pairing on the 32-dimensional side."""

from sage.all import GF, matrix, RealIntervalField
from model import K, W, A, B, b, q0, gamma0, Pset, vec, read, trivial_outside

# Exact signs by isolating the four roots and evaluating with outward rounding.
R = RealIntervalField(4096)
roots = K.defining_polynomial().roots(ring=R, multiplicities=False)
assert len(roots) == 4 and all(
    not x.overlaps(y) for i, x in enumerate(roots) for y in roots[:i]
)


def sign(z, root):
    val = z.polynomial()(root)
    assert 0 not in val
    return 1 if val > 0 else -1


for root in roots:
    assert sign(A, root) == -1 and sign(B, root) == sign(b, root) == 1
    assert all(sign(d, root) == 1 for d in W)


def real_tests(d, x, h):
    for root in roots:
        if sign(d, root) > 0:
            # At either zero of G the form F/h is positive. G has a simple zero.
            assert sign(x * h, root) > 0
        # For d < 0 both forms are definite. Their separate points ensure positivity.


class Place:
    def __init__(self, P):
        self.P = P
        self.e = int(K(2).valuation(P))
        self.F = P.residue_field()
        if self.e:
            assert self.e == 1 and P.norm() == 2
            self.pi = K(2)
        else:
            self.pi = K.uniformizer(P, "positive")
        self.modsign = int((P.norm() - 1) // 2) % 2

    def eight(self, u):
        w = 0
        for i in range(3):
            digit = int(self.F(u))
            w += digit << i
            u = (u - digit) / 2
        assert w % 2 == 1
        return w

    def cls(self, x):
        assert x
        n = x.valuation(self.P)
        u = x / self.pi**n
        if self.e:
            return 4 * int(n % 2) + self.eight(u) // 2
        return 2 * int(n % 2) + int(not self.F(u).is_square())

    def hil(self, x, y):
        if self.e:
            m, u = divmod(x, 4)
            n, v = divmod(y, 4)
            return (u * v + m * v * (v + 1) // 2 + n * u * (u + 1) // 2) % 2
        m, u = divmod(x, 2)
        n, v = divmod(y, 2)
        return (self.modsign * m * n + u * n + v * m) % 2

    def value(self, a, y):
        """One of a +/- sqrt(y) with certified precision for its square class."""
        if not y:
            return self.cls(a)
        n = y.valuation(self.P)
        assert n % 2 == 0
        unit = y / self.pi**n
        if self.e:
            assert self.eight(unit) == 1
            z = K(1)
        else:
            assert self.F(unit).is_square()
            z = K(self.F.lift(-self.F(unit).sqrt()))
        z *= self.pi ** (n // 2)
        assert (z * z - y).valuation(self.P) > n + 2 * self.e
        for _ in range(5):
            arg = min([a - z, a + z], key=lambda t: t.valuation(self.P))
            prec = (z * z - y).valuation(self.P) - z.valuation(self.P) - self.e
            if arg and prec > arg.valuation(self.P) + 2 * self.e:
                return self.cls(arg)
            z = (z + y / z) / 2
        raise AssertionError("insufficient precision")

    def tangent(self, Q, V, U):
        y = (U * Q * U) * V[2] ** 2
        assert y
        return self.value(V[:2] * Q * U, y)


def first():
    rows = read("out0.json")
    assert len(rows) == 90
    loc = {(p, k): (pts, m) for p, k, pts, m in rows}
    assert len(loc) == len(rows) and loc.keys() <= Pset.keys()
    points = list(map(vec, read("conic0.json")))
    assert len(points) == 32
    for d, P in zip(W, points):
        x, y, z = P
        assert x * x == d * y * y + q0 * z * z
        trivial_outside(list(P))
    total = matrix(GF(2), 32, 32)
    for key, prime in Pset.items():
        L = Place(prime)
        classes = [L.cls(d) for d in W]
        if key not in loc:
            assert not any(classes)
            continue
        uv, local = loc[key]
        assert len(uv) == len(local) == 32
        assert all(not L.hil(L.cls(K(q0)), t) for t in classes)
        for i, (d, P) in enumerate(zip(W, points)):
            x, y, z = P
            u, v = vec(uv[i])
            assert u or v
            eta2 = d * u**4 + A * u * u * v * v + B / d * v**4
            assert not eta2 or not L.cls(eta2)
            X = 2 * d * u * u + A * v * v
            Z = gamma0 * v * v
            p = x * X - q0 * z * Z
            square = 4 * d * d * y * y * eta2
            assert p * p - square == q0 * (z * X - x * Z) ** 2
            ell = L.value(p, square)
            assert [L.hil(ell, t) for t in classes] == local[i], (key, i)
        total += matrix(GF(2), local)
    assert total.is_symmetric() and not any(total.diagonal())
    assert total.rank() == 8
    print(
        "first pairing: 32 conics, 2880 local directions, rank",
        total.rank(),
        flush=True,
    )
    return total


if __name__ == "__main__":
    first()
