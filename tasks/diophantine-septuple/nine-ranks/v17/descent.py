"""Initial two-isogeny bounds for V17. Run with SageMath's Python."""

from functools import lru_cache
from itertools import combinations
from pathlib import Path
import json
import random
import sys
from sage.all import AA, GF, QQ, ZZ, NumberField, matrix, polygen

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "quartic13"))
from orbit import outer, anchors

if not __debug__:
    raise RuntimeError("Enable assertion checks")

small = [2, 3, 5, 7, 11, 13, 17, 19, 23]
support = json.loads(Path(__file__).with_name("support.json").read_text())
assert support == sorted(set(support)) and set(small) <= set(support)
assert all(ZZ(p).is_prime(proof=True) for p in support)
U = list(map(QQ, outer(17)))
T = list(map(QQ, anchors)) + [QQ(0)]
used = set(small)


def split(x):
    """For the nonzero rational x, prove all large valuations are +1."""
    y = abs(x.numerator() * x.denominator())
    for p in small:
        y = y.prime_to_m_part(p)
    assert x.denominator().prime_to_m_part(223092870) == 1
    div = []
    for p in support:
        if p > 23 and y % p == 0:
            div.append(p)
            y //= p
    assert y == 1
    used.update(div)
    return div


def small_class(x):
    rem = abs(x)
    z = ZZ(x.sign())
    for p in small:
        e = rem.valuation(p)
        rem //= p**e
        z *= p ** (e % 2)
    assert rem.is_square()
    return z


@lru_cache(None)
def const(i, j):
    a, d = T[i], T[j]
    b, c = [T[k] for k in range(4) if k not in (i, j)]
    e, f = [(x - a) / (x - d) for x in (b, c)]
    x = polygen(QQ, "x")
    v, w = e.squarefree_part(), f.squarefree_part()
    K = NumberField((x * x - v - w) ** 2 - 4 * v * w, "w").optimized_representation()[0]
    assert K.degree() == 4
    return K, K(e).sqrt(), K(f).sqrt()


def curve(i, j, k):
    K, r, s = const(i, j)
    g = (U[k] - T[i]) / (U[k] - T[j])
    G, H = g.numerator(), g.denominator()
    q = small_class(H - G)
    D = (1 - r) * (1 - s) * q
    A = -2 * D * (H * r * s - G)
    t = QQ((r * r * H - G) * (s * s * H - G))
    B = D**2 * t
    C = A * A - 4 * B
    assert C == 4 * D**2 * G * H * (r - s) ** 2
    assert QQ((H - G) / q).is_square()
    primes = [split(t), split(QQ(G * H))]
    assert set(primes[0]).isdisjoint(primes[1])
    places = [[w for p in ps for w in K.primes_above(p)] for ps in primes]
    models = [(A, B), (-2 * A, C)]
    for side in range(2):
        for w in places[side]:
            assert models[side][1].valuation(w) == 1
            assert models[1 - side][1].valuation(w) == 0
    return K, models, places


def local(K, q, models):
    """Sample actual local abscissae, certifying completeness by local duality."""
    p = int(q.smallest_integer())
    pi = K.uniformizer(q, "positive")
    n = 2 + int(q.ramification_index() * q.residue_class_degree()) * (p == 2)
    nf = K.pari_nf()
    pr = q.pari_prime()
    rng = random.Random(1235)
    integral = K.integral_basis()

    def rnd():
        return sum(rng.randint(-6, 6) * x for x in integral)

    @lru_cache(None)
    def h(x, y):
        return int(nf.nfhilbert(x, y, pr)) == -1

    reps = []
    for _ in range(200):
        v = pi if not reps else rnd()
        if not v:
            continue
        reps.append(v)
        M = matrix(GF(2), [[h(x, y) for y in reps] for x in reps])
        if M.rank() == n:
            reps = [reps[j] for j in M.pivots()]
            break
    assert (
        len(reps) == n
        and matrix(GF(2), [[h(x, y) for y in reps] for x in reps]).rank() == n
    )
    active = [[], []]
    codes = [[], []]

    def trial(side, x, torsion=False):
        if not x:
            return
        v = [h(x, y) for y in reps]
        if matrix(GF(2), codes[side] + [v]).rank() == len(active[side]):
            return
        a, b = models[side]
        if torsion:
            assert x == b
        else:
            t = x * (x * x + a * x + b)
            if t and any(h(t, r) for r in reps):
                return
        active[side].append(x)
        codes[side].append(v)

    for side, (a, b) in enumerate(models):
        trial(side, b, True)
        for x in (-a / 2, -a, -b / a, pi, 1 / pi):
            trial(side, x)
    for step in range(6000):
        if sum(map(len, active)) == n:
            break
        for side, (a, b) in enumerate(models):
            u, v = a.valuation(q), b.valuation(q)
            c = (a * a - 4 * b).valuation(q) // 2 - K(2).valuation(q)
            scale = rng.choice(
                [
                    u,
                    v - u,
                    v // 2,
                    v // 2 + 1,
                    v // 2 - 1,
                    u + rng.randint(-6, 6),
                    v - u + rng.randint(-6, 6),
                ]
            )
            if step % 5 == 1:
                x = pi ** int(c + rng.randint(-2, 3)) * rnd() - a / 2
            elif step % 5 == 2:
                x = pi ** int(scale) * rnd() - a / 2
            elif step % 5 == 3:
                x = pi ** int(v - u + rng.randint(0, 5)) * rnd() - b / a
            else:
                x = pi ** int(scale) * rnd()
            trial(side, x)
    assert sum(map(len, active)) == n, (p, n, list(map(len, active)))
    assert all(not h(x, y) for x in active[0] for y in active[1])
    return active


def dims(i, j, k):
    K, models, large = curve(i, j, k)
    arch = []
    for t in K.embeddings(AA):
        neg = [t(b) < 0 or (t(a) > 0 and t(a * a - 4 * b) > 0) for a, b in models]
        assert sum(neg) == 1
        arch.append((t, neg))
    places = [(q, local(K, q, models)) for p in small for q in K.primes_above(p)]

    def sel(side):
        S = large[side] + [q for q, b in places]
        basis = K.selmer_generators(S, 2, proof=True)
        cl2 = sum(
            v % 2 == 0 for v in K.S_class_group(tuple(S), proof=True).invariants()
        )
        assert len(basis) == len(S) + sum(K.signature()) + cl2
        nf = K.pari_nf()
        constraints = []

        def impose(q, x):
            pr = q.pari_prime()
            constraints.append([int(nf.nfhilbert(w, x, pr)) == -1 for w in basis])

        for q in large[1 - side]:
            impose(q, K.uniformizer(q, "positive"))
        for q, b in places:
            for x in b[1 - side]:
                impose(q, x)
        for t, neg in arch:
            if neg[1 - side]:
                constraints.append([t(x) < 0 for x in basis])
        return len(basis) - matrix(GF(2), constraints).rank()

    return sel(0), sel(1)


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "parity"))
    from nine import vector

    wanted = vector(17)
    odd = []
    print("pair shift dim(E) dim(E') initial_bound")
    for i, j in combinations(range(4), 2):
        for k in range(3):
            a, b = dims(i, j, k)
            bound = a + b - 2
            label = j if i == 0 else 6 - i - j
            assert bound % 2 == wanted[3 * k + label - 1]
            if bound % 2:
                odd.append((bound, i, j, k))
            print(f"{i}{j} {k} {a} {b} {bound}", flush=True)
    assert set(support) == used
    print("least odd bound, i, j, k:", min(odd))
