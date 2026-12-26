"""Recompute both rank screens. Every lower bound uses a witness, not a search failure."""

from fractions import Fraction as Q
from itertools import combinations as choose
from collections import Counter
import json
from pathlib import Path
import sys
import rank_screen as rs
import split_rank as sr
from quintic_scan import lower
import elliptic

if not __debug__:
    raise RuntimeError("Enable assertions")


def survey():
    small = rs.primes(360)
    rs.chars = {
        p: [0] + [1 if pow(x, (p - 1) // 2, p) == 1 else -1 for x in range(1, p)]
        for p in small
    }
    U = {}
    two = set()
    five = set()
    ell = set()
    openrows = set()
    rows = list(sr.sample())
    assert len(rows) == len(set(s for s, _, _ in rows)) == 72
    original = json.loads(Path("sup/rows.json").read_text())["rows"]
    ledger = json.loads(Path("sup/selection_ledger.json").read_text())["selected_rows"]
    assert ledger == json.load(open("rows.json"))
    assert {s: t for s, t, old in rows if old} == {
        r["id"]: tuple(map(Q, r["entries"])) for r in original
    }
    for s, t, old in rows:
        assert len(set(t)) == 6 and all(t)
        for a, b in choose(t, 2):
            rs.sqrt(1 + a * b)
        if not old:
            openrows.add(s)
        for n in [6] if old else [6, 5, 4, 3]:
            for idx in choose(range(6), n):
                _, i, bound, missing, _ = sr.test(s, t, idx)
                assert not missing and bound >= 0
                key = s, i
                U[key] = bound
                witness = None
                if n == 6:
                    assert bound == 3
                if n == 5:
                    B = [t[j] for j in idx]
                    witness = lower(B, next(x for x in t if x not in B))
                    assert witness is not None and bound >= 2
                    five.add(key)
                    if bound == 2:
                        two.add(key)
                if n in [3, 4]:
                    if key == ("S3892", "125"):
                        assert t == elliptic.T and bound == 1
                    else:
                        witness = rs.certificate(t, idx, small)
                        assert witness and bound >= 2, key
                        ell.add(key)
                print(json.dumps([s, i, bound, witness], separators=(",", ":")))
    assert (
        len(openrows) == 49
        and len(U) == 2081
        and len(five) == 294
        and len(two) == 12
        and len(ell) == 1714
    )
    assert ("S3892", "12456") in two
    target = json.load(open("targets.json"))
    proofs = {tuple(f.stem.split("-")[:2]) for f in Path("alt").glob("S*-ct.json")}
    assert len(target) == len({s for s, *_ in target})
    need = {(s, i) for s, I, _, _ in target for i in I}
    assert len(need) == 2 * len(target) and need <= five and proofs == need - two
    assert all(U[z] == 4 for z in proofs)
    print(
        "survey",
        len(U),
        "elliptic rank >=2",
        len(ell),
        "quintic rank >=2",
        len(five),
        "direct rank 2",
        len(two),
        "additional CT required",
        len(proofs),
        file=sys.stderr,
    )
    print("direct", sorted(two), file=sys.stderr)


if __name__ == "__main__":
    survey()
