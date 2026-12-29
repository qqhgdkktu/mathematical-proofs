"""Redundant checks of the reductions, coefficients and certificate indices."""

from collections import Counter, defaultdict
from functools import lru_cache
import itertools as it
import numpy as np
from fractions import Fraction
import verify as run
import lift as L
import supports as S
import json, gzip

if not __debug__:
    raise RuntimeError("Run without -O")
BITS = [S.bits(i) for i in range(32)]


def move(i, p):
    return sum(((i >> source) & 1) << dest for dest, source in enumerate(p))


def support_audit(reps):
    # Generate the full orbits, without adopting a column orientation.
    perms = list(it.permutations(range(5)))
    covered = set()
    for cols, words in reps:
        orbit = {
            tuple(sorted(move(w, p) ^ x for w in words))
            for x in range(32)
            for p in perms
        }
        assert covered.isdisjoint(orbit)
        covered.update(orbit)
        assert all(
            w == sum((1 << j) for j in range(5) if cols[j] & (1 << i))
            for i, w in enumerate(words)
        )
    active = {
        s
        for s in it.combinations(range(32), 5)
        if (s[0] ^ s[1]) | (s[0] ^ s[2]) | (s[0] ^ s[3]) | (s[0] ^ s[4]) == 31
    }
    assert covered == active
    print(len(covered), "fully active unordered supports, disjoint orbits", len(reps))


def det(a):
    if not a:
        return 1
    return sum(
        (-1) ** i * row[0] * det([r[1:] for r in a[:i] + a[i + 1 :]])
        for i, row in enumerate(a)
    )


def labeler(words):
    # Choose independent rows and pivot columns. Clear denominators in
    # Cramer's rule, retaining residue classes as well as the free coordinates.
    for rank in [4, 3]:
        for basis in it.combinations(words[:4], rank):
            rows = [BITS[i] for i in basis]
            for pivots in it.combinations(range(5), rank):
                mat = [tuple(x[j] for j in pivots) for x in rows]
                delta = det(mat)
                if delta:
                    break
            if delta:
                break
        if delta:
            break
    assert delta

    @lru_cache(None)
    def label(x):
        entry = tuple(x[j] for j in pivots)
        quot = [det(mat[:i] + [entry] + mat[i + 1 :]) // delta for i in range(rank)]
        return tuple(
            v - sum(q * r[j] for q, r in zip(quot, rows)) for j, v in enumerate(x)
        )

    assert all(label(BITS[w]) == BITS[0] for w in words)
    # This also checks that the chosen rows generate the whole integer lattice.
    return rank, label


def lattice_audit(words, cols, sectors):
    r, label = labeler(words)
    assert r == S.rank(words)
    if r == 3:
        # Determinants of pivot minors certify the lower bound. Check
        # the upper bound without relying on the HNF implementation.
        assert not any(
            det([tuple(BITS[w][c] for c in choice) for w in words[:4]])
            for choice in it.combinations(range(5), 4)
        )
    permutations = [
        [move(i, p) for i in range(32)]
        for p in it.permutations(range(5))
        if all(move(w, p) == w for w in words)
    ]
    targets_seen = set()
    for targets, orbits in sectors:
        anchor = BITS[targets[0]]

        def included(x):
            return label(x) == label(anchor)

        assert set(targets) == {i for i in range(32) if included(BITS[i])}
        targets_seen.update(p[i] for p in permutations for i in targets)
        fixes = [p for p in permutations if all(p[i] == i for i in targets)]
        pairs = {
            (i, j)
            for i, x in enumerate(BITS)
            for j, y in enumerate(BITS)
            if (i or j) and included(tuple(a - b for a, b in zip(x, y)))
        }
        for orbit in orbits:
            i, j = orbit[0]
            assert set(orbit) == {(p[i], p[j]) for p in fixes}
            assert len(orbit) == len(set(orbit)) and pairs.issuperset(orbit)
            pairs.difference_update(orbit)
        assert not pairs
    assert targets_seen == set(range(32))


@lru_cache(None)
def basis_images(q):
    h = 2 * q / 3
    d = h.denominator
    k = d - h.numerator
    t = k - h.numerator
    h = h.numerator
    # Tensor up T(E_ij) explicitly, low output bit last.
    images = {(0, 0): {(0, 0): 1}}
    site = {
        (0, 0): {(0, 0): k, (1, 1): h},
        (1, 1): {(1, 1): k, (0, 0): h},
        (0, 1): {(0, 1): t},
        (1, 0): {(1, 0): t},
    }
    for _ in range(5):
        images = {
            (2 * i + k, 2 * j + l): {
                (2 * r + a, 2 * s + b): p * q
                for (r, s), p in big.items()
                for (a, b), q in small.items()
            }
            for (i, j), big in images.items()
            for (k, l), small in site.items()
        }
    return images


def check_entries(images, words, targets, orbits, q):
    # Work in the input picture. Calculate the 5x5 compression of
    # Phi(O^*R + RO^*) - 2 Phi(O)^* Phi(R) by sparse unit products.
    word = {w: i for i, w in enumerate(words)}
    compressed = {
        ij: [
            (word[x], word[y], z * (2 * q / 3).denominator ** 5)
            for (x, y), z in img.items()
            if x in word and y in word
        ]
        for ij, img in images.items()
    }
    positions = [(i, j, p) for p, orbit in enumerate(orbits) for i, j in orbit]
    terms = defaultdict(list)
    for i, j, p in positions:
        for (x, y), z in images[i, j].items():
            if y in word:
                assert x in targets
                terms[x].append((word[y], p, z))
    rec = Counter()
    for i, j, p in positions:
        for k, l, r in positions:
            if i == k:
                for a, b, z in compressed[j, l]:
                    rec[a, b, p, r] += z
            if j == l:
                for a, b, z in compressed[k, i]:
                    rec[a, b, p, r] += z
    for layer in terms.values():
        for a, p, z in layer:
            for b, r, w in layer:
                rec[a, b, p, r] -= 2 * z * w
    assert {k: x for k, x in rec.items() if x} == L.gram(words, targets, orbits, q)
    return {k: x for k, x in rec.items() if x}


def check_pair(words, op):
    # Source sets in the physical, uncompressed sector.
    units = {p for O in op for p in O}
    possible = []
    for site in range(5):
        e = 1 << site
        moves = {(i // e % 2, j // e % 2) for i, j in units if i ^ j == e}
        if not moves:
            continue
        if len(moves) == 2:
            possible.append(set(words))
        else:
            assert not any((w ^ e) in words for w in words)
            assert all(i != j for i, j in units)
            src = next(iter(moves))[1]
            possible.append({w for w in words if w // e % 2 == src})
    if not S.norule(words, op):
        assert all(
            any(A.isdisjoint(B) for A, B in it.combinations(three, 2))
            for three in it.combinations(possible, 3)
        )


def endpoint_audit(G, op, w):
    # Check the whole modified polynomial, including the uniform slack.
    E, den = L.endpoint(G, w, op)
    h = 2 * L.ROOT_LO / 3
    assert den == 10**18 * h.denominator**10
    for a, b, p, r in it.product(range(5), range(5), range(len(op)), range(len(op))):
        x = G.get((a, b, p, r), 0) * 10**18
        if a == b:
            i, j = op[p][0]
            key = ((i ^ j) & 3) == 0
            c = G.get((0, 0, p, r), 0)
            if a == 0:
                x -= c * (4 if key else 2) * 10**16
            else:
                x += c * (4 if key else -98) * 10**13
            if p == r:
                x -= len(op[p]) * h.denominator**10
        assert E.get((a, b, p, r), 0) == x


def verify_monomials(cols, w, op, k, G):
    keys, groups, nodes = L.layout(cols, w, op, k)
    array = np.array(list(keys), dtype=np.int64)
    assert list(keys.values()) == list(range(len(keys)))
    # An index 5 denotes the unit scalar for a missing second copy.
    for layer, (all_ids, all_nodes) in enumerate(zip(groups, nodes, strict=True)):
        seen = set()
        for ids, rows in zip(all_ids, all_nodes, strict=True):
            for a, b, p in rows.reshape(-1, 3).tolist():
                assert (a, b, p) not in seen
                seen.add((a, b, p))
                assert 0 <= p < len(op) and 0 <= a < 5
                assert b == 5 if k == 1 else 0 <= b < 5 and (layer == 2 or a <= b)
            # Multiply the conjugate of each row by every column.
            bar = np.full(rows.shape[:2] + (2,), 5, dtype=np.int32)
            pos = bar.copy()
            if layer == 0:
                pos[:] = rows[:, :, :2]
            if layer == 1:
                bar[:] = rows[:, :, :2]
            if layer == 2:
                pos[:, :, 0], bar[:, :, 0] = rows[:, :, 0], rows[:, :, 1]
            vals = array[ids]
            assert np.all(vals[:, :, :, 4] == rows[:, :, None, 2])
            assert np.all(vals[:, :, :, 5] == rows[:, None, :, 2])
            for start, B, C in [(0, pos, bar), (2, bar, pos)]:
                both = np.concatenate(
                    np.broadcast_arrays(B[:, :, None, :], C[:, None, :, :]), axis=3
                )
                assert np.array_equal(
                    np.sort(both, axis=3)[:, :, :, :2], vals[:, :, :, start : start + 2]
                )
        assert len(seen) == len(op) * (5 if k == 1 else 15 if layer < 2 else 25)
    expected = Counter()
    for (a, b, p, r), z in G.items():
        for j in range(5) if k == 2 else [5]:
            expected[(*sorted([a, j]), *sorted([b, j]), p, r)] += z
    assert {ij: z for ij, z in expected.items() if z} == L.target(G, k)


def controls():
    for A, valid in [
        ([[3, 2], [2, 3]], True),
        ([[1, 2], [2, 1]], False),
        ([[1, 1], [1, 1]], False),
        ([[-1]], False),
    ]:
        try:
            L.pd(np.array(A, object))
        except (AssertionError, np.linalg.LinAlgError):
            assert not valid
        else:
            assert valid
    # Corrupted stored certificate, with a negative diagonal.
    cols, w = run.TYPES[17]
    t, o = list(S.sectors(cols, w))[2]
    data = L.setup(cols, w, t, o, 2, L.ROOT_LO, True, False)
    with np.load(run.ROOT / "certificates/017-2.npz", allow_pickle=False) as z:
        bad = z["upper"].copy()
    bad[0] = -1
    try:
        L.certify(data, bad)
    except (AssertionError, np.linalg.LinAlgError):
        pass
    else:
        raise AssertionError("Accepted tampered certificate")
    print("PASS positive, indefinite, singular and tampered controls")


def pair_parameters():
    with gzip.open(run.ROOT / "pair/pair.json.gz", "rt") as f:
        x = json.load(f)
    assert tuple(map(Fraction, (x["q"], x["lam"], x["floor"]))) == (
        Fraction(".2213922215771"),
        Fraction(".002"),
        Fraction("1.6e-7"),
    )
    assert (
        list(map(Fraction, x["order"])) == [Fraction("-.04"), 1, -1, 0]
        and x["den"] == 2**110
    )
    assert Fraction(x["q"]) < L.ROOT_LO and L.ROOT_LO + Fraction(1, 10**32) < Fraction(
        3, 4
    )
    print("PASS pair parameters, endpoint perturbation and strict ordering")


if __name__ == "__main__":
    pair_parameters()
    support_audit(run.TYPES)
    plan = run.plan()
    n = m = l = 0
    for i, (c, w) in enumerate(run.TYPES):
        sectors = list(S.sectors(c, w))
        lattice_audit(w, c, sectors)
        for j, (t, o) in enumerate(sectors):
            n += 1
            if (i, j) not in plan:
                check_pair(w, o)
                continue
            k, q, _, _ = run.METHODS[plan[i, j]]
            G = check_entries(basis_images(q), w, t, o, q)
            if i in (17, 18):
                endpoint_audit(G, o, w)
                G, _ = L.endpoint(G, w, o)
            verify_monomials(c, w, o, k, G)
            m += 1
            l += len(G)
    print("PASS Cramer labels, operators, orbits and directional tests", n)
    print(
        "PASS direct tensor expansion and monomial indices",
        m,
        "nonzero coefficients",
        l,
    )
    controls()
