from models import p, prod, forms, get
import subprocess, sys
from math import isqrt


def exact(fs, k, A, B, C):
    # Norm of product. The common scaling here is a rational square.
    n = prod(a * a * C - a * b * B + b * b * A for a, b in fs)
    if n < 0 or isqrt(n) ** 2 != n:
        return False
    # In the quadratic algebra, theta=(-B+sqrt(D))/(2A).
    D = B * B - 4 * A * C
    u, v = k, 0
    for a, b in fs:
        z = 2 * A * b - a * B
        u, v = u * z + v * a * D, v * z + u * a
    t = u * u - D * v * v
    assert t >= 0 and isqrt(t) ** 2 == t
    if v == 0:
        return any(z >= 0 and isqrt(z) ** 2 == z for z in [u, u * D])
    for e in [isqrt(t), -isqrt(t)]:
        if 2 * (u + e) > 0 and isqrt(2 * (u + e)) ** 2 == 2 * (u + e):
            return True
    return False


def scan(s, i, M, H):
    fs, k = forms(s, i, M)
    assert max(abs(j) for a, b in fs for j in (a, b)) < 2**62 and 0 < k < 2**62
    data = " ".join(map(str, [k] + [j for pair in fs for j in pair]))
    out = subprocess.check_output(["./quad", str(H)], input=data, text=True)
    good = [l for l in out.splitlines() if exact(fs, k, *map(int, l.split()))]
    print(
        s,
        i,
        H,
        M,
        data,
        "local",
        len(out.splitlines()),
        "exact",
        len(good),
        good[:10],
        flush=True,
    )


if __name__ == "__main__":
    for s, i in [
        ("S0836", "12346"),
        ("S0836", "123456"),
        ("S1007", "23456"),
        ("S1007", "12346"),
    ]:
        for M in [get(s, i)[0], p.matid(2)]:
            scan(s, i, M, int(sys.argv[1]))
