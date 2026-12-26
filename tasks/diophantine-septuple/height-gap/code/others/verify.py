"""Recompute the three rank bounds, the extra witnesses and all finite Jacobian orders used."""

import json, os, sys
from pathlib import Path

src = Path(sys.argv[1]).resolve()
work = Path(__file__).resolve().parent
os.chdir(src)
sys.path.insert(0, str(src))
from rank_extra import a, Q, rows, test, sqrt, prod
import split_rank as sr
import numpy as np

for sid, I, u in [
    ("S2005", "13456", "2175320/32637"),
    ("S2698", "23456", "-65455/1169616"),
]:
    S = [rows[sid][int(i) - 1] for i in I]
    assert sr.local(sr.model(S)[0])[0] == 4
    print(sid, I, "u", u, "v", sqrt(prod(1 + t * Q(u) for t in S)))
    test(sid, I, [Q(u)])


def count(S, q):
    # Fq^2 = Fq[z]/(z²-d). Norm(a+bz-r)=(a-r)²-db².
    chi = np.full(q, -1, dtype=np.int8)
    z = np.arange(q)
    chi[z * z % q] = 1
    chi[0] = 0
    d = int(np.flatnonzero(chi < 0)[0])
    Y = np.ones(q, dtype=np.int64)
    for t in S:
        Y = Y * (1 + a.red(t, q) * z) % q
    n = q + 1 + int(chi[Y].sum())
    roots = [-pow(a.red(t, q), -1, q) % q for t in S]
    tr = 0
    for i in range(0, (q + 1) // 2, 128):
        b = z[i : min(i + 128, (q + 1) // 2)]
        values = chi[(z[None, :] ** 2 - d * b[:, None] ** 2) % q]
        A = np.ones_like(values)
        for r in roots:
            A *= np.roll(values, r, axis=1)
        tr += 2 * int(A.sum()) - (int(A[0].sum()) if i == 0 else 0)
    return (n * n + q * q + 1 + tr) // 2 - q


for sid, I in [("S0836", "12356"), ("S1007", "12456"), ("S3237", "12356")]:
    T = rows[sid]
    S = [T[int(i) - 1] for i in I]
    bound, witnesses, missing = sr.local(sr.model(S)[0])
    assert bound == 2 and not missing
    data = json.load(open(work / (sid + "-sieve.json")))
    vals = [int(q) for q in data["final"] if data["final"][q] == [0]]
    print(
        sid,
        "upper 2",
        len(vals),
        "prime factors",
        len(str(prod(vals))),
        "digits",
        flush=True,
    )
    for q, N in data["orders"].items():
        assert count(S, int(q)) == N, (sid, q)
    print(sid, len(data["orders"]), "orders confirmed", flush=True)
