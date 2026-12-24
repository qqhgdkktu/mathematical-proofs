"""Reconstruct the table from roots over finite fields for the gap X0^2 - X1^2."""

from itertools import product

from screens import B, isqrt, prod


def other():
    divs = sorted(
        prod(r)
        for r in product(
            *[
                [p**j for j in range(e + 1)]
                for p, e in [
                    (3, 2),
                    (11, 2),
                    (13, 2),
                    (37, 1),
                    (47, 2),
                    (199, 1),
                    (1289, 2),
                ]
            ]
        )
    )
    assert len(set(divs)) == 972 and max(divs) == -B[1]
    return divs


def direct(p, B, i, j):
    roots = {v * v % p: v for v in range(p)}
    ns = next(v for v in range(1, p) if v not in roots)
    mask = [0] * p
    for u in (1, ns):
        for v in roots:
            if all((v + u * b) % p in roots for b in B):
                X, Y = (roots[(v + u * B[k]) % p] for k in (i, j))
                for s in (-1, 1):
                    mask[(X + s * Y) ** 2 * pow(u, -1, p) % p] = 1
    assert mask[0] == 0
    return mask


if __name__ == "__main__":
    from screens import masks

    for p, *t in masks():
        assert t == direct(p, B, 4, 3)
    print(*other())
    for p in range(7, 321, 2):
        if B[1] % p and all(p % v for v in range(2, isqrt(p) + 1)):
            print(p, *direct(p, B, 0, 1))
