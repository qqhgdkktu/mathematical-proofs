"""The fixed biquadratic field and the two isogenous curves, in SageMath."""

import json
from pathlib import Path
import sys
from sage.all import QQ, ZZ, NumberField, polygen, vector, prod

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
BASE = Path(__file__).resolve().parent
T = BASE.parent / "quartic13"
sys.path.insert(0, str(T))
from orbit import outer, anchors  # noqa: E402


def read(n):
    return json.loads((BASE / "data" / n).read_text())


def initial(side):
    return json.loads((T / "experiment" / f"side{side}.json").read_text())


X = polygen(QQ, "x")
K = NumberField(X**4 - 2 * X**3 - 7 * X**2 - 22 * X + 121, "w1")
assert K.signature() == (0, 2) and K.discriminant() == 14400


def field(arr):
    return K([QQ(v) for v in arr])


def vec(arr):
    return vector(K, list(map(field, arr)))


supp = sorted(map(ZZ, json.loads((T / "experiment" / "support.json").read_text())))
small = [p for p in supp if p <= 23]
assert small == [2, 3, 5, 7, 11, 13, 17, 19, 23]


def sf(q):
    n = abs(q.numerator() * q.denominator())
    out = ZZ(q.sign())
    for p in supp:
        e = n.valuation(p)
        n //= p**e
        if e % 2:
            out *= p
    assert n == 1
    return out


r = K([QQ(-4) / 75, QQ(-24) / 275, QQ(-8) / 825, QQ(4) / 825])
s = K([QQ(-27) / 14, QQ(-18) / 55, QQ(9) / 55, QQ(18) / 385])
a0, d0 = map(QQ, anchors[1:])
e0 = QQ(anchors[0])
assert r * r == (e0 - a0) / (e0 - d0) and s * s == a0 / d0
v = QQ(outer(13)[1])
g = (v - a0) / (v - d0)
G, H = g.numerator(), g.denominator()
c = (1 - r) * (1 - s) * sf(H - G)
left = QQ(r * r * H - G)
right = QQ(s * s * H - G)
A = -2 * c * (H * r * s - G)
B = c * c * left * right
a = -2 * A
b = A * A - 4 * B
q0, q = sf(G * H), sf(left * right)
gamma = 4 * c * (left * right / q).sqrt()
assert q * gamma**2 == a * a - 4 * b == 16 * B
S = sorted(set(small + [p for p in supp if not (q * q0) % p]))
assert all(p.is_prime(proof=True) for p in S)
assert prod(p ** (q * q0).valuation(p) for p in S) == abs(q * q0)
Pset = {(int(p), i): P for p in S for i, P in enumerate(K.primes_above(p))}
assert len(S) == 61 and len(Pset) == 147


def trivial_outside(ideal):
    for elements in ([K(1), *ideal], ideal):
        n = abs(K.ideal(elements).norm())
        for p in S:
            n /= p ** n.valuation(p)
        assert n == 1, n


def su(x):
    trivial_outside([x])


def outside_integral(x):
    trivial_outside([x, K(1)])


for x in [b, gamma, B]:
    su(x)
outside_integral(a)
W = vec(initial(0)["classes"])
D = vec(initial(1)["classes"])
assert len(W) == 27 and len(D) == 20
for x in [*W, *D]:
    su(x)
