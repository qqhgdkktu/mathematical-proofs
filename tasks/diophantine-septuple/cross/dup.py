"""One zero edge and ramification over the four two-torsion abscissae.

Run: python3 -B dup.py input109.csv       (Python 3.10+ and cypari2)

If q_xd=0 then x=-1/d. At a finite two-torsion abscissa or infinity
the two translates of that two-torsion point by +/-N have the same
abscissa. A zero of G_d there requires that abscissa to be kx.
Doubling gives X(2P_x)=X(2N)=X(P_x-P_y). Hence P_y=3P_x or -P_x.
The latter contradicts y!=x. We only test the necessary condition
X(3P_x)=ky, which allows both ordinate signs.

For a new zero edge the candidate seventh entry is forced to be -1/b
for an input b. For an existing zero edge, x and d occupy its two ends
in either order. The new entry z occurs as the other marked entry y,
the other unused entry e, or a member of T. No order for z is assumed.
In each case specialize PARI's tripling formula and independently check
its numerator against the tangent and chord identity, then test every
rational root of the resulting polynomial for all six extension squares.

Reproduced log (PARI 2.17.4; outside roots counted per polynomial)
rows 4388 forced reciprocals {'failed_3': 37, 'failed_4': 142, 'failed_5': 26147, 'repeated': 2}
existing S4133 -6713/4820 4820/6713
x=1 d=6 z=e {'degree_0': 4}
x=1 d=6 z=y {'degree_1': 4, 'failed_3': 4, 'outside': 4, 'roots': 4}
x=1 d=6 z=T {'degree_9': 12, 'excluded': 12, 'failed_6': 48, 'outside': 48, 'roots': 60}
x=6 d=1 z=e {'degree_0': 4}
x=6 d=1 z=y {'degree_1': 4, 'failed_3': 4, 'outside': 4, 'roots': 4}
x=6 d=1 z=T {'degree_9': 12, 'excluded': 12, 'failed_6': 48, 'outside': 48, 'roots': 60}
PASS: no new zero edge; no tripling collision on the existing zero edge.
"""
import csv
import hashlib
import sys
from collections import Counter
from itertools import combinations

from cypari2 import Pari

SHA256 = "d10995b7a9c7158d4530970ab25bce1da10957dc8c75fff2da132891b2ac6496"
pari = Pari()
X, Z = pari("x"), pari("z")


def failures(b, value):
    return sum(not (1 + t * value).issquare() for t in b)


def tripling(T, x, y):
    a, b, c = T
    k = a * b * c
    s, t = a + b + c, a*b + a*c + b*c
    E = pari.ellinit([0, t, 0, k*s, k*k])
    num, den = E.ellxn(3)
    u = k*x
    f = (u + a*b)*(u + a*c)*(u + b*c)
    g = 3*u*u + 2*t*u + k*s
    D = g*g - 4*f*(3*u + t)
    # D = 4 f(u) (X(2P)-u); D=0 gives no finite triple if f(u)!=0.
    equation = (num - k*y*den).subst(X, u)
    assert equation == (u - k*y)*D**2 + 8*g*f*D + 64*f**3
    assert equation != 0, "identity needs separate treatment"
    return equation


def rational_roots(poly):
    if poly.poldegree() <= 0:
        return
    factors = poly.factor()
    for i in range(factors.nrows()):
        h = factors[i, 0]
        if h.poldegree() == 1:
            r = -h.polcoef(0) / h.polcoef(1)
            assert poly.subst(Z, r) == 0
            yield r


def examine(b, i, j):
    other = [r for r in range(6) if r not in (i, j)] + [6]
    entries = b + [Z]
    x, d = b[i], b[j]
    assert x*d == -1
    data = {role: Counter() for role in ("e", "y", "T")}
    for anchors in combinations(other, 3):
        for iy in other:
            if iy in anchors:
                continue
            role = "T" if 6 in anchors else "y" if iy == 6 else "e"
            log = data[role]
            poly = tripling([entries[p] for p in anchors], x, entries[iy])
            log["degree_" + str(poly.poldegree())] += 1
            for r in rational_roots(poly):
                log["roots"] += 1
                if r == 0 or r in b:
                    log["excluded"] += 1
                    continue
                count = failures(b, r)
                assert count > 0, (i, j, anchors, iy, r)
                log["outside"] += 1
                log["failed_" + str(count)] += 1
    assert data["e"] == {"degree_0": 4}
    assert data["y"] == {"degree_1": 4, "failed_3": 4, "outside": 4, "roots": 4}
    assert data["T"] == {"degree_9": 12, "excluded": 12, "failed_6": 48,
                         "outside": 48, "roots": 60}
    for role, log in data.items():
        total = sum(v for key, v in log.items() if key.startswith("degree_"))
        assert total == (12 if role == "T" else 4)
        print(f"x={i+1} d={j+1} z={role}", dict(sorted(log.items())))


def main(path):
    if not __debug__:
        raise RuntimeError("Run without -O")
    with open(path, "rb") as stream:
        assert hashlib.sha256(stream.read()).hexdigest() == SHA256
    existing = []
    failed = Counter()
    seen = set()
    with open(path, newline="") as stream:
        for index, row in enumerate(csv.DictReader(stream)):
            b = [pari(s) for s in row["entries"].split()]
            assert len(b) == 6 and all(b) and all(t < u for t, u in zip(b, b[1:]))
            assert row["id"] == f"S{index:04}" and row["entries"] not in seen
            seen.add(row["entries"])
            for i, j in combinations(range(6), 2):
                q = 1 + b[i]*b[j]
                assert q.issquare()
                if not q:
                    existing.append((row["id"], b, i, j))
            for t in b:
                r = -1/t
                if r in b:
                    failed["repeated"] += 1
                else:
                    count = failures(b, r)
                    assert count, (row["id"], r)
                    failed["failed_" + str(count)] += 1
    assert len(seen) == 4388 and sum(failed.values()) == 26328
    assert [(label, i, j) for label, _, i, j in existing] == [("S4133", 0, 5)]
    assert failed == {"failed_3": 37, "failed_4": 142, "failed_5": 26147, "repeated": 2}
    print("rows", len(seen), "forced reciprocals", dict(sorted(failed.items())))
    for label, b, i, j in existing:
        print("existing", label, b[i], b[j])
        examine(b, i, j)
        examine(b, j, i)
    print("PASS: no new zero edge; no tripling collision on the existing zero edge.")


if __name__ == "__main__":
    main(sys.argv[1])
