"""Experimental conics and tangent-symbol matrices. Not used in the theorem.

The saved entries are candidates only. This replay does not certify Selmer
completeness, descent by isogeny, or equality with a global pairing.
"""

import json
from pathlib import Path
from sage.all import QQ, ZZ, GF, NumberField, polygen, matrix
from marks import model
from orbit import outer

root = Path(__file__).parent / "experiment"
primes = json.loads((root / "support.json").read_text())
X = polygen(QQ, "x")
K = NumberField(X**4 - 2 * X**3 - 7 * X**2 - 22 * X + 121, "w1")
nf = K.pari_nf()
a, d, e, f = model(1, 2)
r = K([QQ(-4) / 75, QQ(-24) / 275, QQ(-8) / 825, QQ(4) / 825])
s = K([QQ(-27) / 14, QQ(-18) / 55, QQ(9) / 55, QQ(18) / 385])
assert (r * r, s * s) == (QQ(e), QQ(f))
g = QQ((outer(13)[1] - a) / (outer(13)[1] - d))
G, H = g.numerator(), g.denominator()


def sf(t):
    t = QQ(t)
    u = abs(t.numerator() * t.denominator())
    v = ZZ(t.sign())
    for p in primes:
        if not u % p:
            w = u.valuation(p)
            u //= p**w
            if w % 2:
                assert ZZ(p).is_prime(proof=True)
                v *= p
    assert u == 1
    return v


c = (1 - r) * (1 - s) * sf(H - G)
left, right = QQ(e) * H - G, QQ(f) * H - G
A = -2 * c * (H * r * s - G)
B = c * c * left * right
D0 = (1 - r) * (1 - s) * (1 - g)
scale = A / (-2 * D0 * (r * s - g))
assert scale.is_square() and scale**2 * D0**2 * (r * r - g) * (s * s - g) == B
delta = A * A - 4 * B
q0, q1 = sf(G * H), sf(left * right)
gamma0 = 2 * c * (r - s) * QQ(G * H / q0).sqrt()
gamma1 = 4 * c * QQ(left * right / q1).sqrt()
assert q0 * gamma0**2 == delta and q1 * gamma1**2 == 16 * B


def read(x):
    return K([QQ(c) for c in x])


def replay(side, A, B, q, gamma):
    assert A * A - 4 * B == q * gamma**2
    data = json.loads((root / f"side{side}.json").read_text())
    D = list(map(read, data["classes"]))
    conics = [list(map(read, row)) for row in data["conics"]]
    assert len(D) == len(conics) == [27, 20][side]
    for h, (x, y, t) in zip(D, conics):
        assert h and (x or y or t) and x * x == h * y * y + q * t * t
    extra = [B]
    if side == 0:
        extra.append(c * left * (1 - s) / (1 - r))
    vals = D + extra
    accum = matrix(GF(2), len(D), len(vals))
    seen = set()
    for p, index, directions, stored in data["places"]:
        assert (p, index) not in seen and p >= 2 and ZZ(p).is_prime(proof=True)
        seen.add((p, index))
        P = K.primes_above(p)[index]
        uniformizer = K.uniformizer(P, "positive")
        residue = P.residue_field()
        mat = matrix(GF(2), stored)
        assert len(directions) == len(D)
        for j, (h, (x, y, t), direction) in enumerate(zip(D, conics, directions)):
            u, v, w = map(read, direction)
            f0 = u * u - h * v * v - q * w * w
            beta = x * u - h * y * v - q * t * w
            R, S, T = (
                f0 * x - 2 * beta * u,
                f0 * y - 2 * beta * v,
                f0 * t - 2 * beta * w,
            )
            assert T and beta and R * R == h * S * S + q * T * T
            assert x * R - h * y * S - q * t * T == -2 * beta * beta
            value = (gamma * R - A * T) * 2 * h * T
            assert value
            e = value.valuation(P)
            assert e % 2 == 0
            if p == 2:
                assert nf.nfislocalpower(P.pari_prime(), value, 2)
            else:
                assert residue(value / uniformizer**e).is_square()
            row = [
                int(nf.nfhilbert(-2 * gamma * T, lamb, P.pari_prime())) == -1
                for lamb in vals
            ]
            assert list(mat.row(j)) == row
        accum += mat
    assert seen == {
        (p, i) for p in {p for p, _ in seen} for i in range(len(K.primes_above(p)))
    }
    symbol_count = len(seen) * len(D) * len(vals)
    assert symbol_count == [60291, 28560][side]
    result = accum[:, : len(D)]
    assert (
        not accum[:, len(D) :] and result.is_symmetric() and not any(result.diagonal())
    )
    assert result.rank() == [4, 0][side]
    print(
        "side",
        side,
        "conics",
        len(D),
        "places",
        len(seen),
        "rows",
        len(seen) * len(D),
        "symbols",
        symbol_count,
        "rank",
        result.rank(),
        "nullity",
        result.right_nullity(),
    )
    print(
        "packed rows",
        [sum(int(t) << k for k, t in enumerate(row)) for row in result.rows()],
    )


if __name__ == "__main__":
    replay(0, A, B, q0, gamma0)
    replay(1, -2 * A, delta, q1, gamma1)
