"""Locate two projected binary quartics in the kernel of the mixed pairing."""

from sage.all import GF, matrix, vector, prod
from model import A, W, vec, read


def total(i):
    return sum(matrix(GF(2), row[3]) for row in read(f"out{i}.json"))


T, N = total(0), total(2)
assert T.dimensions() == (32, 32) and N.dimensions() == (21, 32)
M = T.stack(N)
assert M.right_nullity() == 5
projected = []
for name, mask in zip(("g0", "g1", "k3"), (3727293168, 367671276, 3418606876)):
    a, b, c, _, _ = vec(read(name + ".json"))
    xi = (-4 * a * A + 3 * b * b - 8 * a * c) / 3
    assert xi
    v = vector(GF(2), [(mask >> i) & 1 for i in range(32)])
    ratio = xi / prod(d for i, d in enumerate(W) if v[i])
    assert ratio.is_square() and ratio.sqrt() ** 2 == ratio and not M * v
    projected.append(v)
    print("projection", name, mask, "both matrix products vanish")
assert projected[0] + projected[1] == projected[2]
assert matrix(GF(2), projected).rank() == 2
print("independent projections, projected sum verified")
