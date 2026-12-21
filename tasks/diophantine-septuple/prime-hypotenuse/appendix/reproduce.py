"""Rebuild the line census or cross-check the 115 witnesses using PARI/GP."""

import argparse
import csv
import io
import json
from collections import Counter
from math import gcd

from cypari2 import Pari

from certificate import ROOT, bit, bits, factors
from reciprocity import forms

pari = Pari()
pari("default(nbthreads,1)")
pari.allocatemem(256 * 1024 * 1024, silent=True)
if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def expand(z):
    ps, es = pari.factor(z)
    return [int(p) for p, e in zip(ps, es) for _ in range(int(e))]


def signature(fs, A):
    if any(p % 8 != 7 for p in fs):
        return None
    cols = Counter(bits(bit(a, q) for a in A) for q in fs)
    return fs if sum(c % 2 for c in cols.values()) == 1 else []


def rescan():
    out = io.StringIO()
    table = csv.writer(out, lineterminator="\n")
    table.writerow(["k", "P", "Q", "R", "w", "J_factors", "K_factors"])
    full = io.StringIO()
    combined = csv.writer(full, lineterminator="\n")
    combined.writerow(["k", "P", "Q", "R", "w", "J_factors", "K_factors"])
    counts = Counter()
    witnesses = {3, 5, 7, 11, 23, 53, 109, 1787, 67751, 2422087, 1745197}
    for k in range(4_000_000):
        m = 58 + 8400 * k
        n = m - 3
        P, Q, R, w = m // 2, n // 5, m + n, m*m + n*n
        if not all(pari.isprime(t) for t in (P, Q, R, w)):
            continue
        counts["base"] += 1
        A = [-1, 2, 3, 5, Q, P, R]
        js = expand((2*n*n - 9) // 7)
        ks = expand(2*m*m - 9)
        row = [k, P, Q, R, w, "*".join(map(str, js)), "*".join(map(str, ks))]
        diffs = [sorted(set(js) | {7}), sorted(set(ks))]
        d, rp, rm, _, _ = forms(3*R, 20*P*Q, w, A[2:], diffs)
        if d == 2:
            counts["minimal"] += 1
            if rp == rm == 0:
                counts["joint"] += 1
                combined.writerow(row)
                witnesses.update([P, Q, R, w] + js + ks)
        j0, k0 = signature(js, A), signature(ks, A)
        if j0 is None or k0 is None:
            continue
        counts["residues"] += 1
        if not j0 or not k0:
            continue
        assert (d, rp, rm) == (2, 0, 0)
        counts["prime" if len(js) == len(ks) == 1 else "composite"] += 1
        table.writerow(row)
    assert counts == dict(base=2282, residues=77, prime=24, composite=9, minimal=451, joint=114)
    print("Census:", counts)
    cert = {}

    def add(z):
        if z == 2 or str(z) in cert:
            return
        assert pari.isprime(z)
        fs = expand(z - 1)
        for t in fs:
            add(t)
        a = 2
        while any(pow(a, (z - 1) // p, z) == 1 for p in set(fs)):
            a += 1
        cert[str(z)] = [a, fs]

    for z in witnesses:
        add(z)
    return {"primes.json": json.dumps(cert, sort_keys=True, indent=1) + "\n",
            "examples.csv": out.getvalue(), "joint-line.csv": full.getvalue()}


def ranks():
    with (ROOT / "joint-line.csv").open() as f:
        rows = list(csv.DictReader(f))
    for row in rows:
        assert all(pari.isprime(q) for q in
                   [int(row[a]) for a in ("P", "Q", "R", "w")]
                   + list(factors(row["J_factors"]) + factors(row["K_factors"])))
    points = [(58 + 8400 * int(r["k"]), 55 + 8400 * int(r["k"])) for r in rows]
    points.append((1166, 621))
    for m, n in points:
        u, v, w = m*m-n*n, 2*m*n, m*m+n*n
        assert gcd(u, v) == 1 and pari.isprime(w)
        result = []
        for a, b in [(u**4, v**4), (2*u*v, w*w), (-2*u*v, w*w), (u*u, v*v)]:
            E = pari.ellminimalmodel(pari.ellinit([0, a+b, 0, a*b, 0]))
            r = list(map(int, pari.ellrank(E)[:3]))
            result.append(r)
        assert all(t[:2] == [0, 0] for t in result), (m, n, result)
        print(w, result, flush=True)
    print("All", 4 * len(points), "PARI rank intervals are [0,0].")


if __name__ == "__main__":
    options = argparse.ArgumentParser(description=__doc__)
    options.add_argument("mode", choices=["rescan", "ranks", "generate"])
    mode = options.parse_args().mode
    print("PARI", list(pari("version()")))
    if mode == "ranks":
        ranks()
    else:
        for name, text in rescan().items():
            if mode == "generate":
                with open(name, "x") as f:
                    f.write(text)
            else:
                assert (ROOT / name).read_bytes() == text.encode()
        print("Census", "regenerated." if mode == "generate" else "matched byte for byte.")
