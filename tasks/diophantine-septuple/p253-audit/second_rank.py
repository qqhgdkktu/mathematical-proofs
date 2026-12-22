"""A nonzero single Fisher--Yan pairing is sufficient for a rank drop of two."""

import sys, json
from pathlib import Path
from fractions import Fraction as Q
from hashlib import sha256

base = Path(__file__).resolve().parent
sys.path.insert(0, str(base / "ct-audit"))
import audit as A


def test(path, ledger):
    sid, idx, _ = path.stem.split("-")
    entries = ledger[sid]
    five = [Q(entries[int(j) - 1]) for j in idx]
    row = {"entries": [s + 1 for s in five] + [Q(1)]}
    c = json.loads(path.read_text())
    data = path.with_name(path.stem + "_data.json").read_bytes()
    assert sha256(data).hexdigest() == c["certificate"]["companion_sha256"]
    blocks = json.loads(data)["left_blocks"]
    for ii, blk in enumerate(blocks):
        if sid == "S1566" and ii == 0:
            continue
        if -1 not in blk["global_products"][0].values():
            continue
        left = 5 + ii
        F, N, funcs, characters = A.prep(row, c, blk, five=five, left=left)
        total, *_ = A.real(F, N, funcs, characters)
        assert sorted(v["p"] for v in blk["local_rows"]) == blk["support"]
        for rec in blk["local_rows"]:
            sums, m = A.finite(rec, F, N, funcs, characters)
            for h in A.I:
                for label in A.LABELS:
                    total[h][label] *= sums[h][label]
        t = total[0]
        assert [t] * 4 == total == blk["global_products"]
        assert all(t[x] == 1 for x in A.LABELS[:5] + [A.LABELS[left]])
        assert -1 in t.values()
        print(
            sid,
            idx,
            "dim=8",
            "left",
            A.LABELS[left],
            "negative",
            ",".join(v for v in t if t[v] == -1),
            "places",
            len(blk["support"]),
        )
        return sid, idx
    raise AssertionError("no nonzero row")


if __name__ == "__main__":
    A.LABELS.append("eps_3")

    inputs = {r["id"]: r["entries"] for r in json.load(open(base / "rows.json"))}
    rows = [test(p, inputs) for p in sorted((base / "alt").glob("S*-ct.json"))]
    assert len(set(rows)) == len(rows)
    targets = json.loads((base / "targets.json").read_text())
    assert set(rows) <= {(s, i) for s, ix, _, _ in targets for i in ix}
    print("Validated pairings", len(rows))
