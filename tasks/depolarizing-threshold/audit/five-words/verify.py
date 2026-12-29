"""Reproduce the 104 support cases, excluding the separate pair lemma."""

from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from collections import Counter
import argparse
import os

for name in [
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OMP_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
]:
    os.environ[name] = "1"
import numpy as np
from supports import reps, sectors, norule, rank, crit
from lift import setup, solve, propose, certify, BASE, NEAR, ROOT_LO

if not __debug__:
    raise RuntimeError("Run without -O")
ROOT = Path(__file__).resolve().parent
TYPES = list(reps())
METHODS = {
    "one": (1, BASE, 2e-6, 220),
    "two": (2, BASE, 1e-6, 220),
    "close": (2, NEAR, 3e-8, 220),
    "late": (2, NEAR, 3e-8, 480),
    "edge": (2, ROOT_LO, 1e-8, 325),
}


def plan():
    rows = [r.split() for r in (ROOT / "plan.txt").read_text().splitlines()]
    result = {(int(i), int(j)): m for i, j, m in rows}
    assert len(result) == len(rows) == 110
    assert len(TYPES) == 104
    assert Counter(rank(w) for c, w in TYPES) == {3: 15, 4: 89}
    assert [i for i, (c, w) in enumerate(TYPES) if crit(w)] == [17, 18]
    expected = set()
    total = 0
    for i, (cols, words) in enumerate(TYPES):
        for j, (t, o) in enumerate(sectors(cols, words)):
            total += 1
            if norule(words, o):
                expected.add((i, j))
    assert total == 442 and expected == result.keys()
    assert {ij for ij, m in result.items() if m == "edge"} == {(17, 2), (18, 2)}
    assert set(result.values()) == METHODS.keys()
    return result


def one(job):
    i, j, m, mode, folder = job
    k, q, eps, restart = METHODS[m]
    cols, w = TYPES[i]
    t, o = list(sectors(cols, w))[j]
    data = setup(cols, w, t, o, k, q, m == "edge", mode != "read")
    path = folder / f"{i:03d}-{j}.npz"
    if mode == "read":
        with np.load(path, allow_pickle=False) as archive:
            vector = archive["upper"]
    else:
        candidate, _ = solve(data, eps, 1100, restart)
        vector = propose(data, candidate, eps)
    stats = certify(data, vector)
    if mode == "build":
        np.savez_compressed(path, upper=vector)
    return (i, j, m, len(t), len(o), *stats)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=["read", "build", "search"], default="read")
    parser.add_argument("--dir", type=Path, default=ROOT / "certificates")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--only", type=int, choices=range(104))
    args = parser.parse_args()
    if args.mode == "build":
        args.dir.mkdir(parents=True, exist_ok=True)
    records = plan()
    jobs = [
        (i, j, m, args.mode, args.dir)
        for (i, j), m in records.items()
        if args.only in (None, i)
    ]
    jobs.sort(
        key=lambda t: (t[2] not in ("late", "close", "edge"), t[2] == "one", t[0], t[1])
    )
    rows = []
    print(
        "type sector method outputs operators blocks max_dim coefficients", flush=True
    )
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for row in pool.map(one, jobs):
            rows.append(row)
            print(*row, flush=True)
    if args.only is not None:
        print("PASS subset", args.only, "matrix sectors", len(jobs))
    else:
        assert len(rows) == 110
        print(
            "PASS 104 types, 442 sectors, 332 by pair lemma, 110 by integer certificates"
        )
        print("counts", sorted(Counter(row[2] for row in rows).items()))
        print(
            "blocks",
            sum(row[5] for row in rows),
            "max_dim",
            max(row[6] for row in rows),
            "coefficients",
            sum(row[7] for row in rows),
        )
        print("The pair lemma must also be checked separately.")


if __name__ == "__main__":
    main()
