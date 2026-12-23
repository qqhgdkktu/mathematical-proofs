"""Verify all 169 selected nonzero-coordinate obstructions, over both sorts of root pairs."""

import csv
import sys
from collections import Counter, defaultdict

from input_row import prod, square
from quotients import BASE, forms, half, point, small_prime_orders


def model(t, d, shift, edges):
    assert shift in ("O", "S") and len(t) == len(set(t)) == 3 and d not in t
    T = tuple(map(point, t))
    x = point(d)
    n = half(T, shift)
    pairs = edges.split("+")
    assert all(len(e) == 2 and len(set(e)) == 2 and set(e) <= set(t) for e in pairs)
    R = [prod(point(i) for i in e) for e in pairs]
    h = prod(r * (r + n) for r in R)

    def g(y):
        return forms(T, x, n, y)[1]

    if len(R) == 1:
        r = R[0]

        def q(y):
            return g(y - r)
    else:
        r, s = R

        def q(y):
            return (y - 1) ** 2 * g((s - r * y) / (y - 1))

    # Interpolate at 0, 2 and -2. Neither chart uses a division by zero here.
    v = q(0)
    w = (q(2) - q(-2)) / 4
    u = (q(2) + q(-2) - 2 * v) / 8
    assert u * h * v and q(3) == 9 * u + 3 * w + v
    return h * w, h * h * u * v


def check(proof=False):
    if proof:
        from cypari2 import Pari

        pari = Pari(100000000)
        pari.default("nbthreads", 1)
        pari.setrand(20261224)
    seen = set()
    D = defaultdict(set)
    C = Counter()
    log = []
    for row in csv.DictReader((BASE / "witnesses.csv").read_text().splitlines()):
        t, d, shift, pairs = [row[k] for k in ("triple", "anchor", "shift", "edges")]
        assert (t, d, shift, pairs) not in seen
        seen.add((t, d, shift, pairs))
        a, b = model(t, d, shift, pairs)
        x, y = int(row["A"]), int(row["B"])
        assert x * y * (x * x - 4 * y) != 0 and square(a / x) and b == y * (a / x) ** 2
        obs = small_prime_orders(x, y)
        D["".join(sorted(t + d)), shift].add(t)
        C[shift] += 1
        if proof:
            E = pari.ellinit([0, -2 * x, 0, x * x - 4 * y, 0]).ellminimalmodel()[0]
            rr = E.ellrank(0)
            assert int(rr[0]) == int(rr[1]) == 0, (t, d, shift, pairs, rr)
            log.append((t, d, shift, pairs, 0, 0, " ".join(f"{p}/{n}" for p, n in obs)))
    assert C == {"S": 117, "O": 52}
    for w, n, tags in [
        ("S", 52, "1236 1256 1346 1456 2345 2346 2356 2456 3456"),
        ("O", 36, "1235 1456 2456"),
    ]:
        assert sum(len(v) for (a, j), v in D.items() if j == w) == n
        assert (
            sorted(a for (a, j), v in D.items() if j == w and len(v) == 4)
            == tags.split()
        )
    assert not {"145"} & D["1245", "O"] and "145" not in D["1345", "O"]
    if proof:
        print("triple,anchor,shift,edges,lower,upper,reductions")
        for row in log:
            print(*row, sep=",")
    else:
        print(
            "169 models, 88 marked configurations and all torsion tests verified. Use --pari for ranks."
        )


if __name__ == "__main__":
    check("--pari" in sys.argv)
