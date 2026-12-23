"""Small positive and negative controls for exact calculations."""

import csv
from pathlib import Path

from input_row import A, Q, square
from quotients import H, curve, data, forms, half, point
from regular import R, checks
from screens import check


def displacement(T, x, y, z):
    s, h, k = data(T)
    p, v = k * x, k * y
    U = (p - v) ** 2
    V = 2 * (p * v * (p + v + 2 * h) + k * s * (p + v) + 2 * k * k)
    W = (p * v - k * s) ** 2 - 4 * k * k * (p + v + h)
    assert W - V + U == k * k * R((*T, x, y))
    return z * z * U - z * V + W


def main():
    check()
    S = checks()
    assert len(S) == 111
    y = Q(-171988, 263835)
    assert y in S and 1 + y * A[-1] == Q(-295913677751, 618357331449)
    C = tuple(map(point, "145"))
    assert displacement(C, A[-1], y, H(C, 0) / (4 * curve(C, 0))) == 0
    assert all(square(1 + x * w) for x in (A[-1], y) for w in A[:5])
    for row in csv.DictReader(
        (Path(__file__).with_name("quotients.csv")).read_text().splitlines()
    ):
        t = row["triple"]
        d = row["anchor"]
        T = tuple(map(point, t))
        n = half(T, row["shift"])
        x0, y0 = [v for v in A if v not in (*T, point(d))]
        assert displacement(T, x0, y0, H(T, n) / (4 * curve(T, n))) != 0
        assert not (row["shift"] == "O" and t == "145" and d in "23")
    T = tuple(map(Q, (3, 8, 120)))
    n = Q(2880)
    m = Q(1)
    F, G = forms(T, 1, n, m)
    assert F == 8291520**2 and G == 8671680**2
    s, h, k = data(T)
    assert (m * n - k * s) ** 2 == 4 * k * k * (m + n + h)
    assert Q(
        2 * (m * n * (m + n + 2 * h) + k * s * (m + n) + 2 * k * k), k * (m - n) ** 2
    ) == Q(777480, 8288641)
    # A polynomial control at the forbidden boundary x=0.
    assert displacement(T, Q(0), Q(1), Q(1)) == 0
    # Known nonzero solution of a toy square system at even u. Verify the halved gap.
    for u, Q0 in [(8, 1), (-8, 23), (15, 14), (-15, 16)]:
        xi, xj = Q0 + abs(u), abs(Q0 - 2 * abs(u))
        b, c = (xi * xi - Q0 * Q0) // u, (xj * xj - Q0 * Q0) // u
        lam = 2 if u % 2 == 0 else 1
        e = (xi - xj) // lam
        v = u // (lam * lam)
        assert e and e * ((xi + xj) // lam) == (b - c) * v
        w = Q(e * e, v)
        assert w + (b - c) ** 2 / w - 2 * (b + c) == Q(4 * Q0**2, u)
    print("N5 displacement and toy controls passed.")


if __name__ == "__main__":
    main()
