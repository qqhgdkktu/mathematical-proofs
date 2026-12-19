"""Both 2-isogeny Selmer groups for B_{01,2}(13), using cypari2.

Run with Python (without -O) or sage -python. The only input files are
data/d0.json, data/d1.json and a list of rational primes in data/selmer012.json.
Side 0 tests abscissae on E, side 1 those on its 2-isogenous curve E'.
All arithmetic for the real places uses exact rational comparisons.
"""

from fractions import Fraction as F
import json
from math import isqrt
from pathlib import Path

from cypari2 import Pari

if not __debug__:
    raise RuntimeError("Run without -O so that all checks are enabled.")

DATA = Path(__file__).resolve().parent / "data"
P = Pari()
P.allocatemem(1 << 27, silent=True)
poly = P("x^4-x^3-98*x^2-384*x-384")
assert poly.polisirreducible() and poly.poldegree() == 4
nf = P.nfinit(poly)
w = P("x").Mod(poly)
assert P.nfdisc(poly) == 1334025 and list(nf.nf_get_sign()) == [4, 0]
small = [2, 3, 5, 7, 11, 13, 17, 19, 23]


def rat(x):
    y = F(x)
    return P(y.numerator) / y.denominator


def element(coeffs):
    assert len(coeffs) == 4
    return sum(rat(c) * w**i for i, c in enumerate(coeffs))


def add(T, U):
    x, y = T
    a, b = U
    assert x != a or T == U
    m = (3 * x * x + 1202 * x - 4469256) / (2 * y) if T == U else (y - b) / (x - a)
    z = m * m - 601 - x - a
    return z, m * (x - z) - y


def models_from_orbit():
    T, S = (F(0), F(53460)), (F(1296), F(15876))
    for x, y in (T, S):
        assert y * y == (x + 2673) * (x - 972) * (x - 1100)
    assert add(S, S) == (S[0], -S[1])
    U = add(T, add(T, T))
    U = add(U, U)
    u = add(add(T, add(U, U)), add(S, S))[0] / 1485
    a, d, b, t = F(-55, 36), F(-27, 20), F(5, 9), F(0)
    e, f, g = ((z - a) / (z - d) for z in (b, t, u))
    assert e == F(375, 343) and f == F(275, 243)
    r = element(["30/49", "-145/392", "-45/784", "5/784"])
    s = element(["-50/9", "-635/216", "-55/432", "5/144"])
    assert r * r == rat(e) and s * s == rat(f)
    G, H = g.numerator, g.denominator
    v = isqrt(H - G)
    assert v and v * v == H - G
    c = (1 - r) * (1 - s)
    A = -2 * c * (H * r * s - G)
    B = c * c * rat((e * H - G) * (f * H - G))
    C = A * A - 4 * B
    assert C == 4 * c * c * (r - s) ** 2 * G * H
    D = c * (1 - rat(g))
    scale = (P(H) / v) ** 2
    assert A == -2 * D * (r * s - rat(g)) * scale
    assert B == D**2 * rat((e - g) * (f - g)) * scale**2
    return [(A, B), (-2 * A, C)], 49 * r / 5, 27 * s / 5


models, sqrt105, sqrt33 = models_from_orbit()
assert sqrt105**2 == 105 and sqrt33**2 == 33
primes = json.loads((DATA / "selmer012.json").read_text())["primes"]
assert primes == sorted(set(primes)) and set(small) <= set(primes)
assert all(type(p) is int and p > 1 and P(p).isprime() for p in primes)
places = [(p, pr) for p in primes for pr in nf.idealprimedec(p)]
assert len(primes) == 67 and len(places) == 159
lists = [
    [element(x) for x in json.loads((DATA / f"d{side}.json").read_text())]
    for side in range(2)
]


def support(t):
    n = abs(int(t.numerator()) * int(t.denominator()))
    assert n
    ans = set()
    for p in primes:
        while n % p == 0:
            ans.add(p)
            n //= p
    assert n == 1, ("missing divisor", n)
    return ans


def integral(x):
    support(nf.nfalgtobasis(x).denominator())


def s_unit(x):
    # Integrality outside S prevents cancellations between places above p.
    integral(x)
    return support(x.norm())


def global_basis():
    above = []
    for (a, b), ds in zip(models, lists):
        integral(a)
        above.append(s_unit(b) - set(small))
        for d in ds:
            s_unit(d)
    assert not (above[0] & above[1])
    assert set(small) | above[0] | above[1] == set(primes)
    # In particular B and C are units outside S. At every such place,
    # for either equation v(x) cannot be odd: negative v(x) would give
    # v(y^2)=3v(x) and positive v(x) would give v(y^2)=v(x). The
    # 2-dimensional sum therefore forces both images to be all unit
    # classes, so these places impose no further conditions on K(S,2).
    print(
        "S:", len(primes), "rational primes,", len(places), "finite and 4 real places"
    )
    print("Rational primes p > 23 dividing B and C respectively:", *map(len, above))

    # bnfinit is a witness generator. We do not assume its class number
    # or its regulator, and check every required equality of ideals.
    bnf = P.bnfinit(poly, 1)
    pivot = nf.idealprimedec(2)[0]

    def principal_after_localization(pr):
        prime_ideal = nf.idealhnf(pr)
        for J in (prime_ideal, nf.idealmul(prime_ideal, pivot)):
            c, gen = bnf.bnfisprincipal(J)
            if not any(c):
                x = nf.nfbasistoalg(gen)
                assert nf.idealhnf(x) == J
                return x
        raise AssertionError("No ideal witness")

    # The Minkowski bound is 24*sqrt(1334025)/4^4 = 108.28125.
    # Every class has a representative supported on primes of norm <=108.
    # For each missing prime ideal Q, verify (x)=Q or (x)=Q*pivot.
    assert 108 * 4**4 <= 24 * 1155 < 109 * 4**4 and 1155**2 == P.nfdisc(poly)
    extra = []
    for p in range(2, 109):
        if p not in primes and P(p).isprime():
            for pr in nf.idealprimedec(p):
                if nf.idealnorm(pr) <= 108:
                    principal_after_localization(pr)
                    extra.append(p)
    assert extra == [p for p in (41, 97, 103, 107) for _ in range(4)]
    print("Minkowski bound <109, checked", len(extra), "outside prime ideals, Cl_S = 0")

    # Dirichlet's S-unit theorem now gives dimension |S_f|+4.
    # We verify that these S-units reach the bound by localization.
    ambient = [(-P(1)).Mod(poly), *bnf.bnf_get_fu()]
    ambient += [principal_after_localization(pr) for _, pr in places]
    assert len(ambient) == len(places) + 4
    for x in ambient:
        s_unit(x)
    return ambient


def reduce_row(basis, x):
    for k in sorted(basis, reverse=True):
        if (x >> k) & 1:
            x ^= basis[k]
    return x


def rowspace(rows):
    basis = {}
    for x in rows:
        t = reduce_row(basis, x)
        if t:
            basis[t.bit_length() - 1] = t
    return basis


def sign(t):
    return int(t > 0) - int(t < 0)


def quadratic_sign(a, b):
    # Sign of a + b*sqrt(33).
    if not b or sign(a) == sign(b):
        return sign(a)
    if not a:
        return sign(b)
    return sign(a) * sign(a * a - 33 * b * b)


def real_codes():
    cols = [nf.nfalgtobasis(x) for x in [1, sqrt33, sqrt105, sqrt105 * sqrt33]]
    change = P.Mat(cols) ** (-1)
    for t in (1, -1):
        for u in (1, -1):

            def code(x, t=t, u=u):
                a, b, c, d = change * nf.nfalgtobasis(x)
                b, c, d = t * b, u * c, t * u * d
                # x = U + sqrt(105)*V, with U=a+b*sqrt(33), V=c+d*sqrt(33).
                i, j = quadratic_sign(a, b), quadratic_sign(c, d)
                if i * j < 0:
                    i *= quadratic_sign(
                        a * a + 33 * b * b - 105 * (c * c + 33 * d * d),
                        2 * (a * b - 105 * c * d),
                    )
                elif not i:
                    i = j
                assert i
                return int(i < 0)

            # A < 0, B > 0, so no negative abscissa on E. On E' take x=A,
            # whose right hand side is -4AB > 0, witnessing the other sign.
            (A, B), (a, b) = models
            assert code(A) and not code(B) and not code(A * (A * A + a * A + b))
            yield code


def finite_code(p, pr):
    mp = nf.nfmodprinit(pr)
    pi = P(2).Mod(poly) if p == 2 else nf.nfbasistoalg(pr[1])
    assert nf.nfeltval(pi, pr) == 1
    if p == 2:
        assert pr[2] == pr[3] == 1

    def code(x):
        assert x
        e = int(nf.nfeltval(x, pr))
        y = x / pi**e if e else x
        if p != 2:
            unit = int(not nf.nfmodpr(y, mp).issquare())
        else:
            # K_v = Q_2. The unit 1+2a+4b has square class (a,b) mod 8.
            y = (y - 1) / 2
            a = int(nf.nfmodpr(y, mp) != 0)
            b = int(nf.nfmodpr((y - a) / 2, mp) != 0)
            assert a in (0, 1) and b in (0, 1)
            unit = a + 2 * b
        return (e & 1) + 2 * unit

    return code, pi


def finite_images(p, pr, code, pi):
    if p > 23:
        # If v(B) is positive odd and C is a unit, then A is a unit.
        # On E', y^2=x((x-A)^2-4B). If 2v(x-A)>v(B), x is a unit
        # and the RHS has odd valuation. In the opposite strict inequality
        # the bracket is a square by Hensel. The torsion class C is square.
        # The same argument applies after exchanging E,E' (the next
        # isogenous curve has coefficients 4A,16B). The dimension sum
        # forces the other image to be full.
        vals = [int(nf.nfeltval(b, pr)) for a, b in models]
        assert vals in ([1, 0], [0, 1])
        return [{0: 1, 1: 2} if v else {} for v in vals]

    # The class at (0,0) is b. A nonzero x contributes if and only if
    # x(x^2+ax+b) is zero or a local square. The two image dimensions
    # add to 2+[K_v:Q_2] at v|2 and 2 otherwise by composing the two
    # isogenies to obtain [2] and counting their rational kernels.
    width = 3 if p == 2 else 2
    out = [rowspace([code(b)]) for a, b in models]
    units = [P(i).Mod(poly) for i in (1, -1, 3, -3, 5, 7, 2, -2)]
    units.extend(x.Mod(poly) for x in nf.nf_get_zk())
    if p != 2:
        units.extend(x.Mod(poly) + j for j in range(1, p) for x in nf.nf_get_zk()[1:])
    for k in (0, 1, -1, 2, -2, 3, -3, 4, -4, 5, -5, 6, -6, 7, -7, 8, -8):
        for i, (a, b) in enumerate(models):
            for v in {int(nf.nfeltval(a, pr)), int(nf.nfeltval(b, pr)) // 2}:
                power = pi ** (v + k)
                for unit in units:
                    for x in (power * unit, power * unit - a / 2):
                        if sum(map(len, out)) == width:
                            return out
                        if not x:
                            continue
                        y = reduce_row(out[i], code(x))
                        if not y:
                            continue
                        z = x * (x * x + a * x + b)
                        if not z or code(z) == 0:
                            out[i][y.bit_length() - 1] = y
    assert sum(map(len, out)) == width, (p, pr, out)
    return out


def verify():
    basis = global_basis()
    n = len(basis)
    localized_basis = [0] * n
    localizations = [[0] * len(ds) for ds in lists]
    parities = [[0] * len(ds) for ds in lists]
    equations = [[], []]
    offset = 0

    def check(code, images, width, finite):
        nonlocal offset
        assert sum(map(len, images)) == width
        cols = [code(x) for x in basis]
        for j, v in enumerate(cols):
            localized_basis[j] |= v << offset
        for i, ds in enumerate(lists):
            data = [code(d) for d in ds]
            assert all(reduce_row(images[i], v) == 0 for v in data)
            for j, v in enumerate(data):
                localizations[i][j] |= v << offset
                if finite:
                    parities[i][j] |= (v & 1) << offset
            residues = [reduce_row(images[i], v) for v in cols]
            for k in range(width):
                if k not in images[i]:
                    equations[i].append(
                        sum(((v >> k) & 1) << j for j, v in enumerate(residues))
                    )
        offset += width

    counts = [0, 0]
    for p, pr in places:
        code, pi = finite_code(p, pr)
        images = finite_images(p, pr, code, pi)
        if p <= 23:
            print("finite", p, "local dimensions", *map(len, images))
        else:
            counts[int(bool(images[1]))] += 1
        check(code, images, 3 if p == 2 else 2, True)
    print("Places over p>23 with full image on each side:", *counts)
    for code in real_codes():
        check(code, [{}, {0: 1}], 1, False)
    print("Real places: 4 times (0, 1)")
    assert offset == 2 * len(places) + 4 + 4
    assert len(rowspace(localized_basis)) == n
    assert sum(map(len, equations)) == offset
    print("Dimension K(S,2) and rank after localization:", n)
    dims = []
    for side, matrix in enumerate(equations):
        rank = len(rowspace(matrix))
        lower = len(rowspace(localizations[side]))
        assert lower == len(lists[side]) == n - rank
        print(
            "Side",
            side,
            "matrix",
            len(matrix),
            "x",
            n,
            "rank",
            rank,
            "kernel",
            n - rank,
            "list rank",
            lower,
            "valuation rank",
            len(rowspace(parities[side])),
        )
        dims.append(lower)
    assert dims == [32, 21]
    print("Verified both Selmer bases.")


if __name__ == "__main__":
    verify()
