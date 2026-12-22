#!/usr/bin/env python3
"""Regenerate and compare all stored sieve projections of rStation 253 v1.

Usage: python3 archive.py /path/to/unpacked/supplement
Needs a C++17 compiler. Uses no supplement executables or pickle files.
"""
import ast
import hashlib
import json
import os
import re
import subprocess
import sys
import tarfile
import tempfile
from fractions import Fraction
from math import gcd, isqrt, prod
from pathlib import Path

from verify import (HERE, entries, good, model, norm_direction, prime_factors,
                    saturated, tangent, verify_row)


def unpack(buf):
    iterator = iter(buf)

    def get():
        n = b = 0
        while True:
            t = next(iterator)
            n |= (t % 128) << b
            if t < 128:
                return n
            b += 7

    records = {}
    for _ in range(get()):
        q, N, o, g = get(), get(), get(), get()
        A = set()
        for _ in range(get()):
            t = get() - 1
            k = 0
            assert 0 <= t < 16
            for _ in range(get()):
                k += get()
                assert 0 <= k < g and (k, t) not in A
                A.add((k, t))
        assert q not in records
        records[q] = (N, o, g, A)
    assert next(iterator, None) is None
    return records


def mod(x, q):
    return x.numerator * pow(x.denominator, -1, q) % q


def regenerate(program, x, primes):
    inputs = []
    for q in primes:
        assert good(x, q)
        d = [mod(t - x[-1], q) for t in x[:-1]]
        inputs.append(" ".join(map(str, [q] + d)))
    out = subprocess.check_output([program], input="\n".join(inputs) + "\n", text=True)
    records = {}
    for line in out.splitlines():
        p, nc, N, o, *pairs = map(int, line.split())
        assert len(pairs) % 2 == 0 and p not in records
        A = {(k, t) for k, mask in zip(pairs[::2], pairs[1::2])
             for t in range(16) if mask >> t & 1}
        assert len(A) <= nc * gcd(o, 2)
        assert {(0, i) for i in range(6)} | {(1, 0), (o - 1, 0)} <= A
        assert {((-k) % o, t) for k, t in A} == A
        # A known point has kD in J[2] or in +/-D + J[2], and conversely
        # the only translates of +/-D by J[2] lying on C are +/-D.
        R = {(k, t) for k, t in A if all(2 * (k - i) % o for i in [-1, 0, 1])}
        assert len(A) - len(R) == 8 * gcd(o, 2)
        records[p] = (nc, N, o, A, R)
    assert sorted(primes) == sorted(records)
    return records


def transform(x, p, source, record, log):
    """Match both coefficients of the annihilator, including the normalization."""
    nc, N, o, _, _ = record
    assert tuple(map(Fraction, source["sextuple"])) == x
    h, k = map(Fraction, [source["quintic_scale"], source["quintic_offset"]])
    # W = h/(e+1/x6)+k = slope*u+offset. The positive y-coordinate at u=0 is c.
    slope = -h * x[-1] ** 2
    offset = k + h * x[-1]
    W = source["quintic_roots"]
    assert [offset - slope / (t - x[-1]) for t in x[:-1]] == W
    c2 = prod(offset - w for w in W)
    c = Fraction(isqrt(c2.numerator), isqrt(c2.denominator))
    assert c * c == c2
    f, roots = model(x, p)
    dr, _, _ = tangent(f, p, o)
    assert dr == norm_direction(f, p, o)[0]
    a, b = dr
    assert a and b and all((b - a * w) % p for w in roots)
    scl = (N // o) * slope / c
    alpha = mod(scl * (offset * a + slope * b), p)
    beta = mod(-scl * a, p)
    logged = re.search(r"alpha mod p (\d+).*beta mod p (\d+)", log)
    assert alpha and beta and (alpha, beta) == tuple(map(int, logged.groups()))
    assert f"#J(F_p) {N}\n" in log and f"unknown discs {nc-8}\n" in log
    return (alpha, beta), (slope, offset, c)


def sieve(recomputed, p, cutoff, control, exclude):
    """Lift and intersect projections using freshly computed full masks."""
    M = 1
    current = {(0, i) for i in range(16)}
    trajectory = []
    while True:
        for q, (o, A) in recomputed.items():
            if (control and q == p) or (not control and q in exclude):
                continue
            g = gcd(o, M)
            if g == 1 and q != p:
                continue
            proj = {(k % g, t) for k, t in A}
            current = {(k, t) for k, t in current if (k % g, t) in proj}
            if not current:
                break
        if M > 1:
            trajectory.append((M, len(current)))
        if M == cutoff:
            break
        assert cutoff % M == 0
        ell = min(prime_factors(cutoff // M))
        current = {(k + j * M, t) for k, t in current for j in range(ell)}
        M *= ell
    return current, trajectory


def audit_row(row, constraints, log, cert, program):
    x = entries(row)
    name, p, key = row["id"], row["p"], row["key"]
    L, Lc = row["L"], row["Lctrl"]
    excluded = set(row["excl_q"])
    published = unpack(constraints.extractfile(name + ".bin").read())
    # Two additional primes outside the recorded sieve furnish odd index witnesses.
    more = {"S3295": [149], "S0576": [593]}.get(name, [])
    fresh = regenerate(program, x, sorted(published) + more)
    curve = json.load(cert.extractfile(name + "_cert.json"))["curve"]
    read = lambda filename: log.extractfile(filename).read().decode()
    direction, coeff = transform(x, p, curve, fresh[p], read(f"chab_{key}_{p}.out"))
    data = {}
    digest = hashlib.sha256()
    for q, (N, o, g, B) in published.items():
        nc, N1, o1, A, R = fresh[q]
        slope, offset, c = coeff
        assert mod(slope, q) and mod(c, q)
        mod(offset, q)  # Integral coordinate shift.
        assert (N1, o1, gcd(o1, Lc)) == (N, o, g)
        allowed = R if q == p else A
        assert {(k % g, t) for k, t in allowed} == B
        data[q] = (o1, allowed)
        digest.update((json.dumps([q, nc, N1, o1, sorted(A)], separators=(",", ":")) + "\n").encode())
    used = {q for q, (o, _) in data.items() if q not in excluded and (gcd(o, L) > 1 or q == p)}
    assert excluded <= set(data) and p in used
    orders = {q: (N, o) for q, (_, N, o, _, _) in fresh.items()}
    assert gcd(*(N for N, o in orders.values())) == 16
    witnesses = saturated(orders)
    needed = set().union(*(prime_factors(orders[q][0]) for q in used))
    assert needed <= witnesses.keys()
    final, trace = sieve(data, p, L, False, excluded)
    label = "sieve_excl" if excluded else "sieve2"
    original_log = read(f"{label}_{key}.out")
    assert trace == [(int(m), int(n)) for m, n in re.findall(r"L=(\d+) survivors (\d+)", original_log)]
    assert not final
    # Reproduce the original control exactly, including its diagnostic use of flagged q.
    check, _ = sieve(data, p, Lc, True, excluded)
    control_log = read(f"ctrl2_{key}.out")
    logged = re.search(r"survivors w/o p-restriction: (\d+) (\[.*\])", control_log)
    assert {(k, t - 1) for k, t in ast.literal_eval(logged[2])} == check
    assert len(check) == int(logged[1]) == 8 + row["extra_control"]
    assert {(0, i) for i in range(6)} | {(1, 0), (Lc - 1, 0)} <= check
    assert not any((k % data[p][0], t) in data[p][1] for k, t in check)
    return dict(id=name, p=p, alpha_beta=direction, constraints=len(data), used=len(used),
                cycles=sum(v[0] for v in data.values()), index_primes=len(needed),
                extra_witness=more, L=L, survivors=len(final), extra_control=len(check)-8,
                raw_sha256=digest.hexdigest())


def compare_compact(program, groups):
    total = masks = 0
    for rows in groups:
        for row in rows:
            x = entries(row)
            result = verify_row(row)
            rec = regenerate(program, x, sorted(result["orders"]))
            for q, (N, o) in result["orders"].items():
                assert rec[q][1:3] == (N, o)
                total += 1
            for record in result["primes"]:
                nc, N, o, A, R = rec[record["p"]]
                assert nc == record["C"]
                assert sorted(A - R) == record["known"]
                assert sorted(R) == record["unknown"]
                masks += 1
    print(f"COMPACT_MATCH pairs={total} sieve_sets={masks}", flush=True)


def main():
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    source = Path(sys.argv[1])
    rows = json.loads((source / "rows.json").read_text())["rows"]
    ledger = json.loads((source / "selection_ledger.json").read_text())["selected_rows"]
    original = json.loads((HERE / "original.json").read_text())
    additional = json.loads((HERE / "additional.json").read_text())
    alternative = json.loads((HERE / "alternative.json").read_text())
    assert [(r["id"], r["entries"]) for r in additional] == [(r["id"], r["entries"]) for r in alternative]
    assert len(rows) == len(original) == 23 and len(additional) == 2
    assert [(r["id"], r["entries"]) for r in rows] == [(r["id"], r["entries"]) for r in original]
    assert all(any(e["id"] == r["id"] and e["entries"] == r["entries"] and e["ct_status"] == "REFUSED"
                   for e in ledger) for r in additional)
    results = []
    with tempfile.TemporaryDirectory() as work:
        program = str(Path(work) / "local")
        subprocess.run([os.environ.get("CXX", "c++"), "-std=c++17", "-O3",
                        str(HERE / "local.cpp"), "-o", program], check=True)
        compare_compact(program, [original, additional, alternative])
        with tarfile.open(source / "closure" / "constraints_all.tar.xz") as con, \
             tarfile.open(source / "closure" / "closure_outputs.tar.xz") as log, \
             tarfile.open(source / "evidence" / "certificates.tar.xz") as cert:
            for row in rows:
                result = audit_row(row, con, log, cert, program)
                results.append(result)
                print(json.dumps(result, separators=(",", ":")), flush=True)
    print("ARCHIVE_MATCH rows=%d constraints=%d used=%d cycle_steps=%d" %
          (len(results), *(sum(r[k] for r in results) for k in ["constraints", "used", "cycles"])))


if __name__ == "__main__":
    main()
