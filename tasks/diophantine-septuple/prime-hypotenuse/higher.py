"""Conservative rank-zero census. Record only zero upper bounds from PARI."""

import sys
from collections import Counter
from csv import writer
from math import gcd, isqrt

from cypari2 import Pari

from descent import data, dims, models

P = Pari()
P("default(nbthreads,1)")
P.allocatemem(128 * 1024 * 1024, silent=True)


def upper(model, d):
    _, a, b = model
    E = P.ellinit([0, -a - b, 0, a * b, 0])
    R = P.ellrank(E)
    assert 2 + R[1] + R[2] == d, (model, R, d)
    return int(R[1])


def main(bound, output):
    rows = []
    counts = Counter()
    for m in range(2, isqrt(bound) + 1):
        for n in range(1, m):
            if (m + n) % 2 == 0 or gcd(m, n) != 1:
                continue
            u, v, w, _, _ = data(m, n)
            if w > bound:
                break
            if not P.isprime(w):
                continue
            ds = dims(m, n)
            curves = models(m, n)
            counts["prime"] += 1
            if counts["prime"] % 500 == 0:
                print("checked", counts["prime"], flush=True)
            if upper(curves[0], ds[0]) > 0:
                continue
            cp = [upper(curves[i], ds[i]) == 0 for i in [3, 1, 2]]
            cd, plus, minus = cp
            counts["base"] += 1
            counts["both signs"] += int(plus and minus)
            counts["both signs, minimal base"] += int(plus and minus and ds[0] == 2)
            counts["any auxiliary"] += int(any(cp))
            counts["CD"] += int(cd)
            counts["all four"] += int(all(cp))
            counts["CD only"] += int(cd and not plus and not minus)
            rows.append((w, u, v, m, n, ds[0], ds[3], ds[1], ds[2], *map(int, cp)))
    print("PARI", list(P("version()")), counts)
    out = writer(output, lineterminator="\n")
    out.writerow(
        [
            "w",
            "u",
            "v",
            "m",
            "n",
            "d4",
            "d2",
            "d_plus",
            "d_minus",
            "zero_CD",
            "zero_plus",
            "zero_minus",
        ]
    )
    out.writerows(sorted(rows))


if __name__ == "__main__":
    with open(sys.argv[2], "w") as f:
        main(int(sys.argv[1]), f)
