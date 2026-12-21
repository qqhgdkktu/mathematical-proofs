"""PARI cross-check of all two-curve rank zero certificates, via cypari2."""

import sys
from csv import DictReader

from cypari2 import Pari

if not __debug__:
    raise RuntimeError("Run without -O")
P = Pari()
P("default(nbthreads,1)")  # Avoid worker-pool waits on threaded PARI builds.
P.allocatemem(128 * 1024 * 1024, silent=True)


def info(u, v, e):
    a, b = u**e, v**e
    E = P.ellinit([0, a + b, 0, a * b, 0])
    R = P.ellrank(E)
    tors = P.elltors(E)
    assert list(R[:3]) == [0, 0, 0] and list(tors[1]) == [2 * e, 2], (u, v, e, R, tors)
    return list(map(int, R[:3]))


def main(file):
    seen = set()
    with open(file) as f:
        for i, row in enumerate(DictReader(f), 1):
            u, v, w = map(int, (row["u"], row["v"], row["w"]))
            assert w not in seen and P.isprime(w) and w * w == u * u + v * v
            seen.add(w)
            assert int(row["sel_Q"]) == int(row["sel_CD"]) == 2
            info(u, v, 4)
            info(u, v, 2)
            if i % 50 == 0:
                print("pairs checked", i, flush=True)
    assert len(seen) == 510
    print(
        P("version()"),
        len(seen),
        "pairs of curves verified, all ranks [0,0], torsion [8,2] and [4,2]",
    )


if __name__ == "__main__":
    main(sys.argv[1])
