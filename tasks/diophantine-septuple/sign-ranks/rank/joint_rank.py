#!/usr/bin/env python3
"""Exhaust the projected binary data of Theorem rk:main.

Only the Python standard library is needed. All dimensions concern
vectors over F_2, encoded as nonnegative integers. No rational-point
enumeration, external table or floating-point rank calculation occurs.
"""

from itertools import combinations, product


POSITIONS = range(4)
D = (1, 2, 4, 7)
FACES = tuple(
    (a, b, *(j for j in POSITIONS if j not in (a, b)))
    for a, b in combinations(POSITIONS, 2)
)
# A face h and its complement 5-h determine the same partition.
assert all(
    set(FACES[h][2:]) == set(FACES[5 - h][:2]) for h in range(6)
)


def rank(*vectors):
    """Gaussian elimination with the highest set bit as pivot."""
    basis = {}
    for value in vectors:
        while value and value.bit_length() in basis:
            value ^= basis[value.bit_length()]
        if value:
            basis[value.bit_length()] = value
    return len(basis)


def compatible_low(h, g, delta):
    """Lemma rk:low, allowing both orders within each pair."""
    a, b, c, d = FACES[h]
    return any(
        delta != (D[i] ^ D[j])
        and g[i][j] == D[i]
        and g[i][k] == delta
        and g[j][k] == 0
        for i, j in [(a, b), (b, a)]
        for k in (c, d)
    )


def cases(delta, use_sign_condition):
    width = 4 if delta == 8 else 3

    def pair(x, y):
        return x | (y << width)

    for x, y, z in product(range(1 << width), repeat=3):
        g = [[0] * 4 for _ in POSITIONS]
        g[0][1] = g[1][0] = x
        g[0][2] = g[2][0] = y
        g[1][2] = g[2][1] = z
        for i in range(3):
            g[i][3] = g[3][i] = delta ^ D[i] ^ g[i][0] ^ g[i][1] ^ g[i][2]
        assert delta == D[3] ^ g[3][0] ^ g[3][1] ^ g[3][2]
        singleton = [max(2, rank(D[i], *g[i])) for i in POSITIONS]
        partition, base = [], []
        for i, j, k, l in FACES:
            a, b, c, d = D[i], D[j], D[k], D[l]
            u, v = a ^ g[i][j], b ^ g[i][j]
            r, s = c ^ g[k][l], d ^ g[k][l]
            # The two lists of vectors in equation rk:rows.
            aux = rank(
                pair(u, v), pair(g[i][k], g[j][k]), pair(g[i][l], g[j][l])
            )
            self_pair = rank(
                pair(u, a ^ b), pair(g[i][k], r), pair(g[i][l], s), pair(a, u)
            )
            e = int(delta != 0)
            assert 1 + e <= aux <= 3 and 2 <= self_pair <= 4
            partition.append(rank(a ^ b, u, r))
            ratio = rank(a ^ b, g[i][k] ^ g[j][k])
            # All terms of equation rk:total except the partition rank.
            base.append(
                2 * (singleton[i] + singleton[j] + aux + self_pair)
                + 12 + max(1 + e, ratio) + e
            )
        assert partition == partition[::-1]
        for low in [None, 0, 1, 2]:
            if low is not None:
                if partition[low] != 1:
                    continue
                if use_sign_condition and not compatible_low(low, g, delta):
                    continue
            row = tuple(
                base[h] + max(1 if min(h, 5 - h) == low else 2, partition[h])
                for h in range(6)
            )
            yield low, row


def summary(delta):
    entries = list(cases(delta, True))
    return (
        len(entries),
        min(sum(row) for low, row in entries if low is None),
        min(sum(row) for low, row in entries if low is not None),
        min(min(row) for _, row in entries),
        min(max(row) for _, row in entries),
        min(sum(row) for _, row in cases(delta, False)),
    )


if __name__ == "__main__":
    expected = {
        0: (524, 194, 192, 28, 35, 192),
        1: (524, 224, 226, 34, 39, 222),
        3: (520, 224, 240, 35, 40, 222),
        8: (4108, 242, 240, 37, 43, 240),
    }
    print("delta cases no_low one_low min_face max_face relaxed")
    for delta, check in expected.items():
        result = summary(delta)
        print(delta, *result)
        if result != check:
            raise RuntimeError("The published table does not match the enumeration")
