"""The ten-column matrix for the order-four template, using only odd symbols."""

from math import gcd

from descent import bits, data, dims, factors, rank

M = 2**4 * 3**3 * 5**2 * 7**2
m, n = 99, 34
u, v, w, L, H = data(m, n)
lin = [m // 9, n // 2, (m - n) // 5, (m + n) // 7]
P = [3, 5, 7] + lin
U = [q for q in P if u % q == 0]
V = [q for q in P if v % q == 0]
A = [-1] + P + [1, 1]
B = [p if p in U else 1 for p in A[:8]] + [L, H]
assert len(A) == len(B) == 10


def matrix(flip):
    def chi(p, row):
        assert all(z % p for z in row)
        return bits(
            (pow(z, (p - 1) // 2, p) == p - 1) ^ (flip and p in lin and z in lin)
            for z in row
        )

    rows = [bits(y % 4 == 3 for y in B)]
    for p in P:
        if p in U:
            rows.append(
                chi(p, [x if y == 1 else y if x == 1 else 1 for x, y in zip(A, B)])
            )
        else:
            rows.append(chi(p, B))
    return rows + [chi(q, A) for q in [L, H]]


def test():
    assert (u, v, w, L, H) == (8645, 6732, 10957, 15377, 1913)
    assert M == 529200 and all(M % (8 * d) == 0 for d in [9, 2, 5, 7])
    assert len(set(lin + [w, L, H])) == 7
    assert all(factors(x) == (x,) and gcd(x, M) == 1 for x in lin + [w, L, H])
    assert all(prime in [2, 3, 5, 7] for prime in factors(M))
    assert u > v and u % 8 == 5 and L % 8 == H % 8 == 1
    print("basis a", A, "basis b", B)
    for flip in (0, 1):
        eq = matrix(flip)
        roots = [i for i in range(1024) if not any((i & r).bit_count() % 2 for r in eq)]
        print("flip", flip, "rows", *[f"{r:03x}" for r in eq], "kernel", roots)
        assert rank(eq) == 8 and len(roots) == 4
        changes = {(p, q) for p in lin for q in lin if flip and p != q}
        assert dims(m, n, changes, indices=(0, 3)) == [2, 2]
    for sign, x, y in [(1, 322752000, 7922234971200), (-1, 199388280, 2299139824800)]:
        assert y * y == x * (x + sign * 2 * u * v) * (x + w * w) and y != 0


if __name__ == "__main__":
    test()
