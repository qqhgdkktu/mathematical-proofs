"""Independent localization matrices via Hilbert symbols. Run with Sage's Python."""

import json
from itertools import combinations
from pathlib import Path

from sage.all import (
    GF,
    QQ,
    ZZ,
    EllipticCurve,
    block_diagonal_matrix,
    hilbert_symbol,
    kronecker_symbol,
    matrix,
    prod,
)

if not __debug__:
    raise RuntimeError("Enable assertion checks.")

ROOT = Path(__file__).resolve().parent
E = EllipticCurve([0, 601, 0, -4469256, 2857971600])
P, S = E(0, 53460), E(1296, 15876)
A = [QQ(-55) / 36, QQ(-27) / 20, QQ(5) / 9]


def local_block(p, witnesses, roots, classes):
    if p == 0:

        def code(x):
            return [int(x < 0)]
    else:
        if p == 2:
            basis = [-1, 2, 5]
        else:
            ns = ZZ(2)
            while kronecker_symbol(ns, p) != -1:
                ns += 1
            basis = [ns, p]

        def code(x):
            return [(1 - hilbert_symbol(x, b, p)) // 2 for b in basis]

    chars = matrix(GF(2), [code(m) for m in classes])
    rows = []
    for x in map(QQ, witnesses):
        z = [(x - a) if x != a else prod(x - b for b in roots if b != a) for a in roots]
        assert not any(code(prod(z)))
        rows.append([bit for u in z[:4] for bit in code(u)])
    mat = matrix(GF(2), rows)
    assert mat.rank() == len(rows) == 2 * chars.ncols()
    return (
        block_diagonal_matrix([chars] * 4)
        * mat.right_kernel().basis_matrix().transpose()
    )


def verify(h, j):
    packet = json.loads((ROOT / "packets" / f"{h}-{j}.json").read_text())
    outer = [(h * P + k * S)[0] / 1485 for k in range(3)]
    sext = A + outer
    assert len(set(sext)) == 6 and all(sext)
    assert all((1 + a * b).is_square() for a, b in combinations(sext, 2))
    t = [u for u in sext if u != outer[j]]
    w = list(map(ZZ, packet["roots"]))
    assert len(w) == len(set(w)) == 5 and not w[0]
    # The generators use interleaved anchors and translates. Check the
    # affine transformation independently of the order of the five roots.
    models = []
    for a, b in combinations(t, 2):
        for i, k in ((a, b), (b, a)):
            v = (w[1] - w[0]) / (1 / i - 1 / k)
            u = w[0] + v / i
            if {u - v / q for q in t} == set(w) and (v**5 / prod(t)).is_square():
                models.append((u, v))
    assert models
    primes = sorted(ZZ(x) for x in packet["selmer"] if x != "0")
    d = 2 * prod(abs(x - y) for x, y in combinations(w, 2))
    for p in primes:
        assert p.is_prime(proof=True) and d % p == 0
        d = d // p ** d.valuation(p)
    assert d == 1
    classes = [-1] + primes
    blocks = [
        local_block(q, packet["selmer"][str(q)], w, classes) for q in [0] + primes
    ]
    equations = blocks[0]
    for b in blocks[1:]:
        equations = equations.augment(b)
    size = 4 * len(classes)
    assert equations.dimensions() == (size, size)
    r = equations.rank()
    print(h, j, len(primes), size, r, size - r, size - r - 4, flush=True)
    return size - r


if __name__ == "__main__":
    print("h j support size rank Sel2 rank_bound")
    for h in range(3, 16, 2):
        for j in range(3):
            verify(h, j)
