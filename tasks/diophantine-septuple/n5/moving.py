"""Two exact controls for the moving midpoint criterion of Proposition 6.

Both controls are rejected. The first would pass if a zero entry were
permitted, the second if the final edge were omitted.
"""

from itertools import product

from input_row import A, Q, choose, prod, root, square
from quotients import curve, data


def halves(T, x, y):
    # All abscissae of halves of either signed difference.
    _, h, k = data(T)
    X, Y = k * x, k * y
    for eps in (1, -1):
        D = ((root(curve(T, X)) + eps * root(curve(T, Y))) / (X - Y)) ** 2 - h - X - Y
        a, b, c = (root(D + i * j) for i, j in choose(T, 2))
        for u, v in product((1, -1), repeat=2):
            yield D + u * a * b + v * a * c + u * v * b * c


def control(T, d, e, x, y):
    s, h, k = data(T)

    def forms(m, n):
        return (
            (m - n) ** 2,
            2 * (m * n * (m + n + 2 * h) + k * s * (m + n) + 2 * k * k),
            (m * n - k * s) ** 2 - 4 * k * k * (m + n + h),
        )

    values = list(halves(T, x, y))
    count = 0
    for m, n in product(values, repeat=2):
        U, V, W = forms(m, n)
        if not U or (V, W) != (k * (x + y) * U, k * k * x * y * U):
            continue
        assert all(curve(T, z) and square(curve(T, z)) for z in (m, n))
        for a, b in choose(T, 2):
            r = a * b
            assert square(r * (n + r) * (m + r))
        for anchor in (d, e):
            assert anchor * prod(anchor - t for t in T) < 0

            def g(t, anchor=anchor, n=n):
                u, v, w = forms(t, n)
                return k * k * u + k * anchor * v + anchor**2 * w

            a0 = k + anchor * n
            c0 = g(0)
            b0 = g(1) - c0 - a0 * a0
            assert b0 * b0 < 4 * a0 * a0 * c0
            z0 = b0 / (2 * a0)
            marks = {z0}
            for a, b in choose(T, 2):
                r = a * b
                marks.update(a0 * r + eps * root(g(-r)) for eps in (1, -1))
            assert len(marks) == 7
            for sign in (-1, 1):
                w = sign * root(g(m))
                z = w - a0 * m
                assert z not in marks and (c0 - z * z) / (2 * a0 * z - b0) == m
                J = (
                    k
                    * (2 * a0 * z - b0) ** 2
                    * (2 * k * U + anchor * V + 2 * (m - n) * w)
                )
                assert J and square(J)
        delta = root(V**2 - 4 * U * W)
        pair = {(V + eps * delta) / (2 * k * U) for eps in (1, -1)}
        assert pair == {x, y}
        assert square(k * k * U + W) == square(1 + x * y)
        assert not (
            len(set(T + (d, e)) | pair) == 7 and 0 not in pair and square(k * k * U + W)
        )
        count += 1
    return count


def main():
    H = A[:5]
    for y in (Q(0), Q(-171988, 263835)):
        x = A[5]
        assert all(square(1 + v * w) for v in H for w in (x, y))
        assert square(1 + x * y) == (y == 0)
        counts = []
        for T in choose(H, 3):
            d, e = (v for v in H if v not in T)
            if all(a * prod(a - b for b in T) < 0 for a in (d, e)):
                counts.append(control(T, d, e, x, y))
        print(y, counts)
        assert counts and all(c == 8 for c in counts)


if __name__ == "__main__":
    main()
