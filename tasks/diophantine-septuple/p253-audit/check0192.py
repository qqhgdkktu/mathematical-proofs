"""One more torsion witness for S0192. Zero pairing does not imply rank three."""

import json, sys, hashlib
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "ct-audit"))
import audit as A


def test():
    (row,) = [r for r in json.load(open("rows.json")) if r["id"] == "S0192"]
    c = json.load(open("S0192-14.json"))
    blocks = Path("S0192-14_data.json").read_bytes()
    assert hashlib.sha256(blocks).hexdigest() == c["certificate"]["companion_sha256"]
    (blk,) = json.loads(blocks)["left_blocks"]
    F, N, funcs, characters = A.prep(row, c, blk)
    total, *_ = A.real(F, N, funcs, characters)
    assert sorted(v["p"] for v in blk["local_rows"]) == blk["support"]
    for rec in blk["local_rows"]:
        sums, m = A.finite(rec, F, N, funcs, characters)
        for i in A.I:
            for label in A.LABELS:
                total[i][label] *= sums[i][label]
    assert total == blk["global_products"] and all(
        z == 1 for t in total for z in t.values()
    )
    counts = {v["p"]: v["J_Fp"] for v in c["torsion"]["good_prime_orders"]}
    assert counts[59] == 3424 and counts[173] == 33744 and len(counts) == 14
    print("S0192 torsion=16 dim Sel2=7 pairing zero, pairing alone gives 1 <= rank <= 3")


if __name__ == "__main__":
    test()
