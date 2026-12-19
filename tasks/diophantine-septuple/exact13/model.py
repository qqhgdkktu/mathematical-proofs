"""The fixed biquadratic field and the two isogenous curves, in SageMath."""

import json
from pathlib import Path
from sage.all import QQ, ZZ, EllipticCurve, NumberField, polygen, vector, prod

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
BASE = Path(__file__).resolve().parent
anchors = (QQ(-55) / 36, QQ(-27) / 20, QQ(5) / 9)
base_curve = EllipticCurve(QQ, [0, 601, 0, -4469256, 2857971600])
base_point = base_curve(0, 53460)
torsion = base_curve(1296, 15876)
assert 3 * torsion == 0


def outer(h):
    return [(h * base_point + j * torsion)[0] / 1485 for j in range(3)]


def read(n):
    return json.loads((BASE / "data" / n).read_text())


X = polygen(QQ, "x")
K = NumberField(X**4 - X**3 - 98 * X**2 - 384 * X - 384, "w")
assert K.signature() == (4, 0) and K.discriminant() == 1334025


def field(arr):
    return K([QQ(v) for v in arr])


def vec(arr):
    return vector(K, list(map(field, arr)))


supp = sorted(map(ZZ, read("selmer012.json")["primes"]))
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


r = field(["30/49", "-145/392", "-45/784", "5/784"])
s = field(["-50/9", "-635/216", "-55/432", "5/144"])
a0, d0 = map(QQ, anchors[:2])
e0 = QQ(anchors[2])
assert r * r == (e0 - a0) / (e0 - d0) and s * s == a0 / d0
v = QQ(outer(13)[2])
g = (v - a0) / (v - d0)
G, H = g.numerator(), g.denominator()
assert H > G and (H - G).is_square()
c = (1 - r) * (1 - s)
left = QQ(r * r * H - G)
right = QQ(s * s * H - G)
A = -2 * c * (H * r * s - G)
B = c * c * left * right
a = -2 * A
b = A * A - 4 * B
q0, q = sf(G * H), sf(left * right)
coords = read("coordinates.json")
assert q0 > 0 and q > 0
gamma0 = field(coords["gamma0"])
assert gamma0**2 * q0 == b
gamma = field(coords["gamma"])
assert q * gamma**2 == a * a - 4 * b == 16 * B
S = sorted(set(small + [p for p in supp if not (q * q0) % p]))
assert S == supp and all(p.is_prime(proof=True) for p in S)
assert prod(p ** (q * q0).valuation(p) for p in S) == abs(q * q0)
# A recorded marker vanishes at one prime over p. Prime labels are
# independent of any order in which the software enumerates the primes.
Pset = {}
for p, i, label in coords["labels"]:
    assert p in S and (p, i) not in Pset
    (chosen,) = [P for P in K.primes_above(p) if field(label) in P]
    Pset[p, i] = chosen
assert set(Pset.values()) == {P for p in S for P in K.primes_above(p)}
assert len(S) == 67 and len(Pset) == 159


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


for x in [b, gamma, gamma0, B]:
    su(x)
outside_integral(a)
W = vec(read("d0.json"))
D = vec(read("d1.json"))
assert len(W) == 32 and len(D) == 21
for x in [*W, *D]:
    su(x)
assert any(q0.valuation(p) == 1 for p in S if p > 23)
assert any(q.valuation(p) == 1 for p in S if p > 23)
