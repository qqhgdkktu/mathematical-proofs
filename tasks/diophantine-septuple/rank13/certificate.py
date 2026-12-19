"""Direct verification of both isogeny Selmer groups.

Uses only cypari2, the Python standard library and local certificates.
The file data/space.json contains generators and samples for the local images.

The field has signature (0,2), absolute discriminant 14400. The
Minkowski bound is below 19. All prime ideals of norm below 19 are in
S, so Cl(O_{K,S}) vanishes and dim K(S,2)=|S|+2. The supplied classes
are checked to attain this dimension using local squareclasses.

At small places the two local Kummer images have dimensions adding to
2+[K_v:Q_2] at v|2, and 2 elsewhere. This follows by composing the
dual isogenies to get [2] and counting their rational kernels.  We
test x values directly for both images and stop only when the two lower
bounds reach that sum. At every larger place here either v(B) or
v(B') is odd and positive, and the other valuation is zero. If v(B)
is positive odd then x((x-A)^2-4B) can be square for nonzero x only
when x is square, by comparing the even and odd valuations of the
two terms in parentheses. Thus side 1 is trivial there and side 0 is
full, with the analogous argument on switching sides.
"""

from cypari2 import Pari
from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError("Enable assertion checks.")

HERE = Path(__file__).resolve().parent
EXP = HERE.parent / "quartic13" / "experiment"
P = Pari()
P.allocatemem(1 << 27, silent=True)
pol = P("x^4-2*x^3-7*x^2-22*x+121")
nf = P.nfinit(pol)
w = P("x").Mod(pol)
assert P.nfdisc(pol) == 14400 and list(nf.nf_get_sign()) == [0, 2]
small = [2, 3, 5, 7, 11, 13, 17, 19, 23]
support = json.loads((EXP / "support.json").read_text())
ledger = [json.loads((EXP / f"side{side}.json").read_text()) for side in range(2)]
certificate = json.loads((HERE / "data" / "space.json").read_text())


def rat(y):
    f = F(y)
    return P(f.numerator) / f.denominator


def elem(cs):
    assert len(cs) == 4
    return sum(rat(y) * w**i for i, y in enumerate(cs))


def add(U, V):
    x, y = U
    u, v = V
    assert x != u or U == V
    slope = (3 * x * x + 1202 * x - 4469256) / (2 * y) if x == u else (y - v) / (x - u)
    x1 = slope * slope - 601 - x - u
    return x1, slope * (x - x1) - y


def factor(t, primes):
    n = abs(int(t.numerator()) * int(t.denominator()))
    assert n
    ans = {}
    for p in primes:
        while n % p == 0:
            ans[p] = ans.get(p, 0) + 1
            n //= p
    assert n == 1
    return ans


def squarefree(t):
    t = F(t)
    h = 1 if t > 0 else -1
    for p, k in factor(rat(t), support).items():
        if k % 2:
            assert P(p).isprime()
            h *= p
    t /= h
    a = F(isqrt(t.numerator), isqrt(t.denominator))
    assert a * a == t
    return h, rat(a)


def scaled_models():
    T = (F(0), F(53460))
    S = (F(1296), F(15876))
    U = add(T, add(T, T))
    U = add(U, U)
    u = add(S, add(T, add(U, U)))[0] / 1485
    g = (u + F(27, 20)) / (u - F(5, 9))
    G, H = g.numerator, g.denominator
    e, f = F(32, 375), F(-243, 100)
    r = elem(["-4/75", "-24/275", "-8/825", "4/825"])
    s = elem(["-27/14", "-18/55", "9/55", "18/385"])
    assert r * r == rat(e) and s * s == rat(f)
    h, v = squarefree(H - G)
    c = (1 - r) * (1 - s) * h
    assert h == 7
    A = -2 * c * (H * r * s - G)
    B = c * c * rat((e * H - G) * (f * H - G))
    D = (1 - r) * (1 - s) * (1 - rat(g))
    scale = (H / v) ** 2
    assert A == -2 * D * (r * s - rat(g)) * scale
    assert B == D**2 * rat((e - g) * (f - g)) * scale**2
    q0, v0 = squarefree(G * H)
    q1, v1 = squarefree((e * H - G) * (f * H - G))
    return [(A, B, q0, 2 * c * (r - s) * v0), (-2 * A, A * A - 4 * B, q1, 4 * c * v1)]


models = scaled_models()
candidates = [[elem(x) for x in t["classes"]] for t in ledger]
generators = [elem(x) for x in certificate["generators"]]
above = [{p for p in factor(b.norm(), support) if p > 23} for a, b, q, h in models]
assert not (above[0] & above[1])
primes = sorted(set(small) | above[0] | above[1])
assert all(P(p).isprime() for p in primes)
places = [(p, pr) for p in primes for pr in nf.idealprimedec(p)]


def integral_outside_S(x):
    for v in nf.nfalgtobasis(x):
        factor(v.denominator(), primes)


def unit_outside_S(x):
    integral_outside_S(x)
    factor(x.norm(), primes)


def global_checks():
    for x in generators:
        unit_outside_S(x)
    for side, (a, b, q, gamma) in enumerate(models):
        assert a * a - 4 * b == q * gamma * gamma
        integral_outside_S(a)
        for t in [b, gamma, rat(q).Mod(pol)] + candidates[side]:
            unit_outside_S(t)
        conics = ledger[side]["conics"]
        assert len(conics) == len(candidates[side])
        for d, row in zip(candidates[side], conics):
            x, y, t = map(elem, row)
            assert x * x == d * y * y + q * t * t
            for z in (x, y, t):
                integral_outside_S(z)
            content = nf.idealadd(nf.idealadd(x, y), t)
            factor(nf.idealnorm(content), primes)
        # Recorded primes must occur with every place above them.
        counted = [(row[0], row[1]) for row in ledger[side]["places"]]
        keep = {p for p, _ in counted}
        assert keep <= set(primes)
        assert sorted(counted) == [
            (p, i) for p in sorted(keep) for i in range(len(nf.idealprimedec(p)))
        ]
    print(
        "S:",
        len(primes),
        "primes,",
        len(places),
        "places, all 47 conics primitive outside S",
    )


def reduce_row(b, x):
    for i in sorted(b, reverse=True):
        if x >> i & 1:
            x ^= b[i]
    return x


def rowspace(rows):
    b = {}
    for x in rows:
        r = reduce_row(b, x)
        if r:
            b[r.bit_length() - 1] = r
    return b


def dyadic_classes(pr):
    # There is a unique dyadic prime with e=f=2, so 8O=P^6.
    # Since 6>2e, Hensel's lemma tests squares by reduction modulo 8.
    assert pr[2] == pr[3] == 2 and len(nf.idealprimedec(2)) == 1

    def rep(x):
        return tuple(int(c % 8) for c in nf.nfalgtobasis(x))

    units = {}
    for v in product(range(8), repeat=4):
        x = nf.nfbasistoalg(P.Col(v))
        if not nf.nfeltval(x, pr):
            units[v] = x
    code = {rep(y * y): 0 for y in units.values()}
    assert len(units) == 3072 and len(code) == 96
    dim = 0
    for t, y in units.items():
        if t in code:
            continue
        more = {rep(units[v] * y): i + (1 << dim) for v, i in code.items()}
        assert len(more) == len(code) and not (more.keys() & code.keys())
        code.update(more)
        dim += 1
    assert dim == 5 and len(code) == len(units)
    return lambda x: code[rep(x)]


def local_code(p, pr):
    pi = nf.nfbasistoalg(pr[1])
    assert nf.nfeltval(pi, pr) == 1
    if p == 2:
        unit = dyadic_classes(pr)
    else:
        mp = nf.nfmodprinit(pr)

        def unit(t):
            return int(not nf.nfmodpr(t, mp).issquare())

    def code(x):
        e = int(nf.nfeltval(x, pr))
        u = x / pi**e if e else x
        return 2 * unit(u) + (e & 1)

    return code


def images(p, pr, code):
    if p > 23:
        i = int(p in above[1])
        v = nf.nfeltval(models[i][1], pr)
        assert v > 0 and v % 2 and nf.nfeltval(models[1 - i][1], pr) == 0
        out = [{}, {}]
        out[i] = {0: 1, 1: 2}
        return out
    out = []
    for (a, b, _, _), xs in zip(models, certificate["samples"][str(p)]):
        # The rational 2-torsion point (0,0) contributes the class of b.
        rows = [code(b)]
        for cs in xs:
            x = elem(cs)
            assert x
            y2 = x * (x * x + a * x + b)
            if not y2 or code(y2) == 0:
                rows.append(code(x))
        out.append(rowspace(rows))
    assert len(out) == 2 and sum(map(len, out)) == (6 if p == 2 else 2)
    return out


def verify():
    global_checks()
    n = len(places) + 2
    assert len(generators) == n
    matrix = [[], []]
    recorded = [{row[0] for row in di["places"]} for di in ledger]
    ambient = [0] * n
    parities = [[0] * len(row) for row in candidates]
    small_images = {}
    omitted = [0, 0]
    shift = 0
    for j, (p, pr) in enumerate(places):
        code = local_code(p, pr)
        image = images(p, pr, code)
        width = 6 if p == 2 else 2
        cols = [code(g) for g in generators]
        ambient = [x | (y << shift) for x, y in zip(ambient, cols)]
        shift += width
        dim = []
        for i in range(2):
            values = [code(d) for d in candidates[i]]
            assert all(reduce_row(image[i], x) == 0 for x in values)
            if p not in recorded[i]:
                omitted[i] += 1
                assert not any(values)
            dim.append((len(image[i]), len(rowspace(values))))
            parities[i] = [x | ((y & 1) << j) for x, y in zip(parities[i], values)]
            rem = [reduce_row(image[i], x) for x in cols]
            for k in range(width):
                if k not in image[i]:
                    matrix[i].append(
                        sum(((v >> k) & 1) << col for col, v in enumerate(rem))
                    )
        if p in small:
            small_images.setdefault(p, []).append(dim)
    for p, values in small_images.items():
        print("above", p, "(local dimension, image of list) per side:", values)
    assert len(rowspace(ambient)) == n
    print("K(S,2) localization rank", n, "omitted places with trivial lists:", omitted)
    for i in range(2):
        r = len(rowspace(matrix[i]))
        t = len(rowspace(parities[i]))
        assert t == len(candidates[i]) == n - r
        print(
            "side",
            i,
            "matrix",
            len(matrix[i]),
            "x",
            n,
            "rank",
            r,
            "kernel",
            n - r,
            "list parity rank",
            t,
        )


if __name__ == "__main__":
    verify()
