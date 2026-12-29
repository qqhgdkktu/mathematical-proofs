"""One- and two-copy certificates. Floats propose, integers decide."""

import itertools as it
import numpy as np
from collections import defaultdict, Counter
from fractions import Fraction
from flint import fmpz_mat

if not __debug__:
    raise RuntimeError("Run without -O")
BASE = Fraction(681, 3076)
NEAR = Fraction(".22139222155")
ROOT_LO = Fraction(".22139222157712458061741315580171")
UNIT = 1 << 48
# The special bound is proved with a uniform safety margin.
assert BASE < NEAR < ROOT_LO and 120 * Fraction(1, 10**32) < Fraction(1, 10**18)


def denominator(q):
    return (2 * q / 3).denominator ** 10


def gram(words, targets, orbits, q=BASE):
    h = 2 * q / 3
    D, H = h.denominator, h.numerator
    T, K = D - 2 * H, D - H
    assert (2 * K, 2 * H) == (D + T, D - T)

    # G[a,b,p,r] multiplies conjugate(u_a W_p) u_b W_r.
    def image(i, j, x):
        if (i ^ j) & (j ^ x):
            return 0
        r, s = (i ^ j).bit_count(), (j ^ x).bit_count()
        return T**r * K ** (5 - r - s) * H**s

    rho = defaultdict(list)
    for a, x in enumerate(words):
        for b, y in enumerate(words):
            for k in range(32):
                z = image(x, y, k)
                if z:
                    rho[x ^ y ^ k, k].append((b, a, z * D**5))
    layers = defaultdict(list)
    A = Counter()
    for p, o in enumerate(orbits):
        for i, j in o:
            for a, x in enumerate(words):
                z = image(i, j, x)
                if z:
                    assert i ^ j ^ x in targets
                    layers[i ^ j ^ x].append((a, p, z))
            for r, o2 in enumerate(orbits):
                for k, l in o2:
                    if i == k:
                        for a, b, z in rho.get((l, j), ()):
                            A[a, b, p, r] += z
                    if j == l:
                        for a, b, z in rho.get((i, k), ()):
                            A[a, b, p, r] += z
    for layer in layers.values():
        for a, p, z in layer:
            for b, r, v in layer:
                A[a, b, p, r] -= 2 * z * v
    assert all(A[b, a, r, p] == v for (a, b, p, r), v in A.items())
    return {k: v for k, v in A.items() if v}


def pd(M):
    assert M.dtype == object and np.array_equal(M, M.T)
    if len(M) == 1:
        assert M[0, 0] > 0
        return
    Y = (M / max(M.diagonal())).astype(float)
    assert min(Y.diagonal()) > 0
    d = 1 / np.sqrt(np.diag(Y))
    U = np.linalg.inv(np.linalg.cholesky(d[:, None] * Y * d)) * d
    U = U / abs(U).max()
    B = fmpz_mat(np.rint(U * 2**48).astype(np.int64).tolist())
    A = fmpz_mat(M.tolist())
    R = B * A * B.transpose()
    assert all(2 * row[i] > sum(map(abs, row)) for i, row in enumerate(R.tolist()))


def layout(cols, words, op, k):
    # Layer 0 is holomorphic, 1 antiholomorphic, 2 mixed (only k=2).
    # All keys are indexed by sorted unstarred and starred monomials.
    def wt(v):
        return tuple(
            sum((v >> j) & 1 for j, c in enumerate(cols) if c == a)
            for a in sorted(set(cols))
        )

    w = np.array([wt(x) for x in words])
    z = np.array([wt(O[0][0]) for O in op]) - np.array([wt(O[0][1]) for O in op])
    for mask, O in zip(z, op):
        assert all(np.array_equal(np.subtract(wt(i), wt(j)), mask) for i, j in O)
    keys = {}
    groups = []
    vertices = []
    for sg in [1, -1, 0] if k == 2 else [1, -1]:
        blocks = defaultdict(list)
        pairs = (
            it.combinations_with_replacement(range(5), k)
            if sg
            else it.product(range(5), repeat=2)
        )
        for ab in pairs:
            a, b = ab if k == 2 else (ab[0], 5)
            d = sg * w[a] if k == 1 else sg * (w[a] + w[b]) if sg else w[a] - w[b]
            for p, row in enumerate(z + d):
                blocks[tuple(row)].append((a, b, p))
        bysize = defaultdict(list)
        nodes = defaultdict(list)
        for block in blocks.values():
            u = []
            for a, b, p in block:
                v = []
                for c, d, q in block:
                    if sg == 1:
                        key = (a, b, c, d, p, q)
                    elif sg == -1:
                        key = (c, d, a, b, p, q)
                    else:
                        key = (min(a, d), max(a, d), min(c, b), max(c, b), p, q)
                    v.append(keys.setdefault(key, len(keys)))
                u.append(v)
            bysize[len(block)].append(u)
            nodes[len(block)].append(block)
        groups.append([np.array(b, dtype=np.int32) for b in bysize.values()])
        vertices.append([np.array(b, dtype=np.int32) for b in nodes.values()])
    assert all(
        np.array_equal(
            np.sort(np.concatenate([v.ravel() for v in group])), np.arange(len(keys))
        )
        for group in groups[:2]
    )
    return keys, groups, vertices


def target(G, k):
    if k == 1:
        return {(a, 5, b, 5, p, r): x for (a, b, p, r), x in G.items()}
    T = Counter()
    for (a, b, p, r), x in G.items():
        for i in range(5):
            T[min(a, i), max(a, i), min(b, i), max(b, i), p, r] += x
    return {l: v for l, v in T.items() if v}


def endpoint(G, words, op):
    # e is word zero in the list. Its two flag bits are 11.
    assert words in ((3, 12, 20, 24, 0), (19, 12, 20, 24, 0))
    same = [(o[0][0] & 3) == (o[0][1] & 3) for o in op]
    assert sum(same) == 96 and len(op) == 160
    for xy, o in zip(same, op):
        assert all(
            (i & 3, j & 3)
            in ([(0, 0), (1, 1), (2, 2), (3, 3)] if xy else [(0, 3), (3, 0)])
            for i, j in o
        )
    for (a, b, p, r), z in G.items():
        assert (same[p] == same[r]) == ((a == 0) == (b == 0))
    # Multiply the numerator by 10^18. This also clears 50*1000.
    scale = 10**18
    E = Counter({l: z * scale for l, z in G.items()})
    for (a, b, p, r), z in G.items():
        if a or b:
            continue
        # X block: B -> (1-2/50)B, A -> A+(2/50000)||v||^2 B.
        # Y block: D -> (49/50)D, C -> C-(49/50000)||v||^2 D.
        E[0, 0, p, r] -= (2 if same[p] else 1) * (scale // 50) * z
        for l in range(1, 5):
            E[l, l, p, r] += (2 if same[p] else -49) * (scale // 50000) * z
    # Subtract 10^-18 ||u||^2 ||W||_HS^2. The basis uses sums over disjoint orbits.
    den = denominator(ROOT_LO)
    for a in range(5):
        for p, O in enumerate(op):
            E[a, a, p, p] -= den * len(O)
    return {l: z for l, z in E.items() if z}, den * scale


def setup(cols, words, tg, op, k, q=BASE, special=False, search=True):
    keys, groups, vertices = layout(cols, words, op, k)
    G = gram(words, tg, op, q)
    den = denominator(q)
    if special:
        assert q == ROOT_LO and k == 2
        adjusted, exactden = endpoint(G, words, op)
    else:
        adjusted, exactden = G, den
    rhs = target(adjusted, k)
    assert rhs.keys() <= keys.keys()
    exact = np.array([rhs.get(l, 0) for l in keys], object)
    if not search:
        return exact, None, None, groups, vertices, exactden
    m = len(op)
    L = np.linalg.cholesky(
        np.array(
            [
                [
                    sum(G.get((i, i, p, q), 0) for i in range(5)) / (5 * den)
                    for q in range(m)
                ]
                for p in range(m)
            ]
        )
    )
    J = np.linalg.inv(L)
    h = np.empty(len(keys))
    for ids, node in zip(groups[0], vertices[0], strict=True):
        a, b, p = node.transpose(2, 0, 1)
        F = (
            J[p[:, :, None], p[:, None, :]]
            * (a[:, :, None] == a[:, None, :])
            * (b[:, :, None] == b[:, None, :])
        )
        if k == 2:
            F /= np.sqrt(1 + (a != b).astype(int))[:, :, None]
        h[ids] = F @ ((exact[ids] / exactden).astype(float)) @ F.transpose(0, 2, 1)
    return exact, L, h, groups, vertices, exactden


def mixed(groups, n):
    if len(groups) == 2:
        return np.array([], np.int32)
    return np.concatenate([v.ravel() for v in groups[2]])


def propose(data, proposal, eps):
    exact, L, h, groups, vertices, den = data
    n = len(h)
    perm = mixed(groups, n)
    assert proposal.shape == (2 * n + len(perm),)
    out = []
    for z in range(1, len(groups)):
        start = 2 * n
        for ids, node in zip(groups[z], vertices[z], strict=True):
            a, b, p = node.transpose(2, 0, 1)
            F = (
                L[p[:, :, None], p[:, None, :]]
                * (a[:, :, None] == a[:, None, :])
                * (b[:, :, None] == b[:, None, :])
            )
            if z == 1 and len(groups) == 3:
                F *= np.sqrt(1 + (a != b).astype(int))[:, :, None]
            if z == 1:
                B = proposal[n + ids]
            else:
                B = proposal[start : start + ids.size].reshape(ids.shape)
                start += ids.size
            C = (
                F
                @ ((B + B.transpose(0, 2, 1)) / 2 + np.eye(ids.shape[-1]) * (eps / 4))
                @ F.transpose(0, 2, 1)
            )
            assert np.max(abs(C)) < 100
            A = np.rint((C + C.transpose(0, 2, 1)) * (UNIT // 2)).astype(np.int64)
            i, j = np.triu_indices(ids.shape[-1])
            out.append(A[:, i, j].ravel())
        if z == 2:
            assert start == len(proposal)
    return np.concatenate(out)


def certify(data, vector):
    # The verifier uses only the integer target and integer block layout.
    exact, _, _, groups, _, den = data
    assert vector.ndim == 1 and vector.dtype == np.int64
    res = exact * UNIT
    sizes = []
    start = 0
    for group in groups[1:]:
        for ids in group:
            i, j = np.triu_indices(ids.shape[-1])
            stop = start + len(ids) * len(i)
            vals = vector[start:stop].reshape(len(ids), len(i))
            A = np.empty(ids.shape, dtype=np.int64)
            A[:, i, j] = vals
            A[:, j, i] = vals
            A = A.astype(object)
            for block in A:
                pd(block)
                sizes.append(len(block))
            np.subtract.at(res, ids, A * den)
            start = stop
    assert start == len(vector)
    for ids in groups[0]:
        for block in res[ids]:
            pd(block)
            sizes.append(len(block))
    return len(sizes), max(sizes), len(exact)


def solve(data, eps, limit=800, restart=220):
    # Relaxed Douglas-Rachford with small Anderson history. Only a proposal.
    _, _, h, groups, _, _ = data
    h = h.copy()
    for v in groups[0]:
        h[v.diagonal(axis1=1, axis2=2)] -= eps
    n = len(h)
    k = len(groups)
    perm = mixed(groups, n)
    factor = np.sqrt(np.bincount(perm, minlength=n)) if k == 3 else None

    def pull(x):
        if k == 2:
            return np.concatenate((x, x))
        return np.concatenate((x, x, (x / factor)[perm]))

    def push(x):
        y = x[:n] + x[n : 2 * n]
        return y if k == 2 else y + np.bincount(perm, weights=x[2 * n :]) / factor

    arr = groups[0] + [v + n for v in groups[1]]
    start = 2 * n
    if k == 3:
        for v in groups[2]:
            arr.append(np.arange(start, start + v.size).reshape(v.shape))
            start += v.size
    x = pull(h / k)
    vals = []
    diffs = []
    aa = 7 if k == 2 else 5
    for step in range(limit + 1):
        y = np.zeros_like(x)
        for ids in arr:
            e, V = np.linalg.eigh(x[ids])
            mask = e[:, 0] < 0
            if np.any(mask):
                neg = np.minimum(e[mask], 0)
                y[ids[mask]] = (V[mask] * neg[:, None, :]) @ V[mask].transpose(0, 2, 1)
        res = h - push(x - y)
        if np.max(abs(res)) < eps / 250:
            return x - y, step
        delta = pull((res + push(y)) / k) - y
        if step >= restart and (
            step in (220, 350, 480, 620, 740, restart) or step > 800 and step % 150 == 0
        ):
            x -= y
            diffs = []
            vals = []
            continue
        if len(diffs) >= aa:
            diffs.pop(0)
            vals.pop(0)
        diffs.append(delta)
        vals.append(x + delta * (1.4 if k == 2 else 1.35))
        A = np.array(diffs)
        mat = A @ A.T
        w = np.linalg.solve(
            mat + 1.0e-9 * np.eye(len(A)) * mat[-1, -1], np.ones(len(A))
        )
        w /= w.sum()
        x = w @ np.array(vals)
    raise ArithmeticError("No candidate found. No claim follows.")
