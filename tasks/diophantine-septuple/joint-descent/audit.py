"""Cross-check finite computations from the paper. Python 3.10+, C++17.
No rank calculations. No network. Temporary tables are removed on exit."""

import json
from functools import cache
from itertools import product, combinations
from math import gcd, isqrt, prod
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import sys
import os

if not __debug__:
    raise RuntimeError("Run without -O")

HOME = Path(__file__).resolve().parent
P = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
Q = (3, 7, 11, 19, 23)
ROWS = json.loads((HOME / "tangents.json").read_text())
POINTS = {(k, s): (tuple(x), tuple(y)) for k, s, x, y in ROWS}
assert len(ROWS) == len(POINTS) == 2969


def compare_first(path):
    import support

    cxx = path / "direct"
    run(
        [
            os.getenv("CXX", "c++"),
            "-std=c++17",
            "-O3",
            str(HOME / "audit.cpp"),
            "-o",
            str(cxx),
        ],
        check=True,
    )
    file = path / "direct.rows"
    run([str(cxx), str(path / "direct.tc"), str(file)], check=True)
    table = dict(
        tuple(map(int, s.split()))
        for s in (path / "direct.tc").read_text().splitlines()
    )
    t = support.coefficients()
    assert table == {k: v for k, v in t.items() if v is not None}
    with (path / "python.rows").open("w") as f:
        W, _ = support.enumerate_lists(t, output=f)
    raw = file.read_bytes().splitlines()
    assert sorted(raw) == sorted((path / "python.rows").read_bytes().splitlines())
    assert len(set(raw)) == len(raw) == 113326
    print("identical rows", len(raw), "coefficients", len(table), flush=True)
    return file, W


@cache
def factors(n):
    A = tuple(p for p in P if n % p == 0)
    assert prod(A) == n
    return A


@cache
def mask(n):
    assert n > 0
    v = 0
    for j, p in enumerate(P):
        while n % p == 0:
            n //= p
            v ^= 1 << j
    assert isqrt(n) ** 2 == n
    return v


@cache
def unmask(n):
    return prod(p for j, p in enumerate(P) if n >> j & 1)


@cache
def vertex(a, b):
    D = a * a + b * b
    d = unmask(mask(D))
    k = isqrt(D // d)
    assert d * k * k == D
    return k, d, (mask(2 * k * (k + a)) if d == 1 and k + a else 0)


def parse(row):
    z = list(map(int, row.split()))
    return list(zip(z[::2], z[1::2]))


def orbit(row):
    V = [(0, 0)]
    for a, b in parse(row):
        k, d, h = vertex(a, b)
        if d == 1:
            V.append((mask(k), h))
    assert len({k for k, h in V}) == len(V)
    return min(
        tuple(sorted((unmask(k ^ m), unmask(h ^ s)) for k, h in V if k != m))
        for m, s in V
    )


@cache
def norm_factor(s):
    # Choose the same tangent centre by explicit Gaussian multiplication.
    a, b = 1, 0
    for p in factors(s):
        x, y = {2: (1, 1), 5: (1, 2), 13: (3, 2), 17: (1, 4), 29: (5, 2), 37: (1, 6)}[p]
        a, b = a * x - b * y, a * y + b * x
    assert a * a + b * b == s
    return a, b, 1


@cache
def setup(k, s):
    t = unmask(mask(k) ^ mask(s))
    A, B = POINTS[k, s]
    assert A[0] > 0 and B[1] > 0 and 2 * k % s == 0
    out = []
    for D, R in [((1, 1, -s), norm_factor(s)), ((2, -s, -t), A), ((2, -s, t), B)]:
        assert (
            len(R) == 3 and gcd(*R) == 1 and sum(d * r * r for d, r in zip(D, R)) == 0
        )
        # Try the other tangent charts first. The correction differs by a square.
        forms = []
        for j in [2, 1, 0, -1]:
            if j != -1 and R[j] == 0:
                continue
            u, v, w = [
                d * r * (-1 if j == i else 1) for i, (r, d) in enumerate(zip(R, D))
            ]
            forms.append((u, v, w, -prod(D) * D[j] * R[j] ** 2 if j >= 0 else 1))
        out.append(forms)
    return t, out


def symbol(z, p):
    assert z
    j = 1
    while z % p == 0:
        j = -j
        z //= p
    return j * (z % 8 if p == 2 else pow(z, (p - 1) // 2, p))


def evaluate(F, p, a, b, c, w):
    out = []
    for forms, y, z, u in zip(F, (a, a, b), (b, c, c), (c, w, w)):
        for f, g, h, r in forms:
            v = f * y + g * z + h * u
            if v % (8 if p == 2 else p):
                out.append(v * r)
                break
        else:
            raise AssertionError((F, p, a, b, c, w))
    return symbol(out[0] * out[1], p), symbol(out[0] * out[2], p)


@cache
def sqrt_table(s, n):
    r = [[] for _ in range(n)]
    for x in range(n):
        r[s * x * x % n].append(x)
    return r


@cache
def even(s, t):
    # Brute force over (a,b), solve separately for c,w. No parity shortcuts in the equations.
    L = []
    C, W = sqrt_table(s, 32), sqrt_table(t, 32)
    for a, b in product(range(32), repeat=2):
        for c in C[(a * a + b * b) % 32]:
            for w in W[(a * a - b * b) % 32]:
                if c == 1 or (not c % 2 and w == 1):
                    L.append((a, b, c, w))
    return L


def possible(s, t, p):
    if p == 2:
        yield from even(s % 32, t % 32)
    else:
        C, W = sqrt_table(s % p, p), sqrt_table(t % p, p)
        for b in range(p):
            for c, w in product(C[(1 + b * b) % p], W[(1 - b * b) % p]):
                yield 1, b, c, w


@cache
def descent(k, s):
    t, F = setup(k, s)
    div = [1]
    places = factors(k if k % 2 == 0 else 2 * k)
    for p in places:
        div += [p * d for d in div]
    # Enumerate actual signed divisors directly instead of solving affine equations.
    B = [(1 << len(div)) - 1 for _ in div]
    for p in places:
        ok = {evaluate(F, p, *v) for v in possible(s, t, p)}
        groups = {}
        for j, d in enumerate(div):
            h = symbol(d, p)
            groups[h] = groups.get(h, 0) | (1 << j)
        for i, d in enumerate(div):
            a = symbol(-d, p)
            B[i] &= sum(v for b, v in groups.items() if (a, b) in ok)
    out = []
    for x, b in zip(div, B):
        while b:
            bit = b & -b
            out.append((-x, div[bit.bit_length() - 1]))
            b -= bit
    return tuple(out)


@cache
def circle(p):
    for a, b in product(range(p), repeat=2):
        if (a * a + b * b) % p != 1:
            continue
        L = {}
        u, v = 1, 0
        while (u, v) not in L:
            L[u, v] = len(L)
            u, v = (u * a - v * b) % p, (u * b + v * a) % p
        if len(L) == p + 1:
            return L
    raise AssertionError(p)


@cache
def rotations(k, s, p):
    t, F = setup(k, s)
    L = [0] * (p + 1)
    marks = {}
    for i, (A, B) in enumerate(descent(k, s)):
        tag = (symbol(A, p), symbol(B, p))
        marks[tag] = marks.get(tag, 0) | 1 << i
    W = sqrt_table(t % p, p)
    for a, b in product(range(p), repeat=2):
        if (a * a + b * b - s) % p:
            continue
        j = circle(p)[
            (a * a - b * b) * pow(s, -1, p) % p, 2 * a * b * pow(s, -1, p) % p
        ]
        for w in W[(a * a - b * b) % p]:
            L[j] |= marks.get(evaluate(F, p, a, b, 1, w), 0)
    return L


def edges(T):
    V = [(1, 1), *T]
    return tuple(
        tuple(unmask(mask(a) ^ mask(b)) for a, b in zip(V[i], V[j]))
        for i in range(1, len(V))
        for j in range(i)
    )


def assignments(V, p, prev):
    # Circle elements are exponents of a generator. Visit vertices in fixed order.
    tab = [rotations(*e, p) for e in V]

    def visit(angle, marks):
        j = len(marks)
        if j == len(tab):
            yield tuple(marks)
            return
        for a in range(p + 1):
            new = []
            for b in angle:
                z = prev[j + len(new)] & tab[j + len(new)][(a - b) % (p + 1)]
                if not z:
                    break
                new.append(z)
            else:
                yield from visit(angle + [a], marks + new)

    yield from visit([0], [])


def full(V):
    return tuple((1 << len(descent(*e))) - 1 for e in V)


def check_mixed(row, p):
    U = []
    for a, b in parse(row):
        k, d, h = vertex(a, b)
        if k % p == 0:
            assert a % p == b % p == 0
            k, a, b = k // p, a // p, b // p
        r = pow(k, -1, p)
        U.append(
            [
                ((x * a - y * b) * r % p, (x * b + y * a) * r % p)
                for (x, y), j in circle(p).items()
                if j % 2 == 0
            ]
        )
    R = [vertex(a, b)[0] for a, b in parse(row)] + [1]

    def fit(i, j, u, v):
        m = R[i] * R[j] // gcd(R[i], R[j]) ** 2
        w = (u[0] * v[0] + u[1] * v[1]) % p
        return not w or m % p and pow(m * w, (p - 1) // 2, p) == 1

    for i, D in enumerate(U):
        U[i] = [u for u in D if fit(i, 7, u, (1, 0))]
    return any(
        all(fit(i, j, x[i], x[j]) for i, j in combinations(range(7), 2))
        for x in product(*U)
    )


def check(path, W=None):
    raw = path.read_bytes().splitlines()
    cl = {row: orbit(row) for row in raw}
    types = {x: edges(x) for x in set(cl.values())}
    assert W is None or W == types.keys()
    assert {e for V in types.values() for e in V} == POINTS.keys()
    print("canonical orbits", len(types), flush=True)
    for e in POINTS:
        descent(*e)
    print("recomputed all 2969 descents by signed divisors", flush=True)
    states = {T: {full(V)} for T, V in types.items() if all(full(V))}
    separate = set(states)
    print("nonempty", len(states), flush=True)
    assert len(states) == 10051
    for p, u, v in zip(Q, [10051, 1230, 1230, 1230, 138], [10051, 643, 223, 47, 4]):
        separate = {
            T for T in separate if next(assignments(types[T], p, full(types[T])), None)
        }
        states = {
            T: {r for old in L for r in assignments(types[T], p, old)}
            for T, L in states.items()
            if T in separate
        }
        states = {T: L for T, L in states.items() if L}
        print(
            "cyclic group",
            p,
            "independent",
            len(separate),
            "linked",
            len(states),
            flush=True,
        )
        assert (len(separate), len(states)) == (u, v)
    print("remaining", sorted(states))
    L = [r for r, T in cl.items() if T in states]
    assert len(L) == 912
    for p, n in [(3, 32), (7, 0)]:
        L = [r for r in L if check_mixed(r, p)]
        assert len(L) == n
        print("direct residue products", p, "remaining", len(L))
    print("AUDIT OK")


if __name__ == "__main__":
    if len(sys.argv) > 1:
        assert len(sys.argv) == 2
        check(Path(sys.argv[1]))
    else:
        with TemporaryDirectory() as tmp:
            check(*compare_first(Path(tmp)))
