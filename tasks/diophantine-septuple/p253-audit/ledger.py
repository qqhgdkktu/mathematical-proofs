"""Reconcile paper 109 v2, the 38 exclusions of 253 v1 and this audit. Preserve row order."""

import csv, json
from pathlib import Path
from fractions import Fraction

if not __debug__:
    raise RuntimeError("Assertions required")


def build():
    t = {
        r["id"]: list(map(Fraction, r["entries"].split()))
        for r in csv.DictReader(open("census/sextuples.csv"))
    }
    r = list(csv.DictReader(open("census/cxsweep_final.csv")))
    assert len(r) == len(t) == len({x["id"] for x in r}) == 4388
    s = {
        x["id"]: int(x["height"])
        for x in r
        if x["complete"] == "True" and x["bound_CX"] == "3"
    }
    assert len(s) == 1729
    ids = {a for a in s if s[a] <= 60000}
    excl = set(json.load(open("census/excluded.json")))
    rows = json.load(open("rows.json"))
    assert len(ids) == 110 and len(excl) == 38 and excl <= ids and len(rows) == 72
    assert ids - excl == {r["id"] for r in rows}
    for i in ids:
        assert max(max(abs(x.numerator), x.denominator) for x in t[i]) == s[i]
    targs = {
        k: (a, [str(x) for x, _ in p]) for k, a, _, p in json.load(open("targets.json"))
    }
    assert len(targs) == 14 and set(targs) <= {
        r["id"] for r in rows if r["ct_status"] != "RANK_ONE"
    } - {"S3389", "S4106", "S3892"}
    out = []
    for r in rows:
        k = r["id"]
        assert list(map(Fraction, r["entries"])) == t[k] and r["height"] == s[k]
        u = r["ct_status"]
        quotients, work = [], []
        if u == "RANK_ONE":
            stat = "253 confirmed"
        elif k in ["S3389", "S4106"]:
            stat = "additional rank one"
        elif k == "S3892":
            stat = "elliptic and quintic"
            quotients = ["125", "12456"]
            work = ["47"]
        elif k in targs:
            stat = "two quintics"
            quotients, work = targs[k]
        else:
            stat = "unresolved here"
        out.append(
            [k, s[k], u, stat, "/".join(quotients), "/".join(work), *r["entries"]]
        )
    assert (
        sum(x[3] == "253 confirmed" for x in out) == 23
        and sum(x[3] == "unresolved here" for x in out) == 32
    )
    return out


if __name__ == "__main__":
    import sys

    w = csv.writer(sys.stdout, lineterminator="\n")
    w.writerow(
        [
            "id",
            "height",
            "paper253_status",
            "assessment",
            "factors",
            "working_primes",
            "t1",
            "t2",
            "t3",
            "t4",
            "t5",
            "t6",
        ]
    )
    w.writerows(build())
