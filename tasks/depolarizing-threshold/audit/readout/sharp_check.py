"""Small exact bracketing tool. No dependencies beyond Python."""

from fractions import Fraction as Q


def passes(y, b):
    """Check inequality (10a) at y = k^2, y>=9; all arithmetic rational."""
    assert b >= 2 and y >= 9
    D = (y + 1) / 2
    w = (y + 3) / (4 * y)
    z = (D - 1) / (D**b - 1)
    h = 3 * (y - 1) ** 2 / (16 * y)
    a = 1 + 2 * w * z
    c = w * w * (1 - z)
    r = h * h - a - c
    return r <= 0 or 4 * a * c >= r * r


def bracket(b, places):
    scale = 10**places
    lo = scale // 5
    hi = scale // 4

    def allowed(k):
        return passes(Q(3 * scale, k) - 3, b)

    assert not allowed(lo) and allowed(hi)
    while hi - lo > 1:
        m = (hi + lo) // 2
        if allowed(m):
            hi = m
        else:
            lo = m
    assert allowed(hi) and not allowed(lo)
    return f"0.{lo:0{places}d}", f"0.{hi:0{places}d}"


if __name__ == "__main__":
    for b in range(2, 15):
        print(b, *bracket(b, 19))
