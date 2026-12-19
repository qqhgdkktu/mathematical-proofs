"""Audit the recorded signs, not the definitions of the Cassels--Tate functions."""

import gzip
import json
from hashlib import sha256
from pathlib import Path
from math import prod
from fractions import Fraction
from arithmetic import outer, anchors


def check(label, size, support, margin):
    folder = Path(__file__).resolve().parent / "experiments"

    def read(name):
        return gzip.decompress((folder / (name + ".json.gz")).read_bytes())

    original = json.loads(read(label))
    companion = read(label + "_data")
    assert sha256(companion).hexdigest() == original["certificate"]["companion_sha256"]
    u = outer(13)
    t = [u[0], anchors[0], anchors[1], u[1], anchors[2], u[2]]
    target = (
        [-1 / v for v in t]
        if label == "ct13new"
        else [-v for i, v in enumerate(t) if i != 3] + [0]
    )
    assert list(map(Fraction, original["curve"]["roots_e"])) == target
    recorded = original["pairing"]
    assert (
        len(recorded["support"]) == support and recorded["min_stability_bits"] == margin
    )
    assert recorded["matrix"] == [[1] * size for _ in range(size)]
    blocks = json.loads(companion)["left_blocks"]
    assert len(blocks) == size - 2
    for block in blocks:
        finite = block["local_rows"]
        assert sorted(row["p"] for row in finite) == sorted(block["support"])
        assert len(block["real_rows"]) == 4
        for i in range(4):
            real = [
                s["products"]
                for row in block["real_rows"]
                for s in row["hyperplanes"][i]["sheets"]
            ]
            assert len(real) == 8 and all(v == real[0] for v in real)
            for name in recorded["full_basis"]:
                symbols = [row["hyperplane_products"][i][name] for row in finite] + [
                    real[0][name]
                ]
                assert set(symbols) <= {-1, 1}
                assert prod(symbols) == block["global_products"][i][name] == 1
        print(
            label,
            block["left_label"],
            len(finite),
            "finite places. All four recorded products agree and are +1.",
        )
    assert original["conclusion"]["rank_upper"] == size


if __name__ == "__main__":
    check("ct13j1", 4, 141, 54)
    check("ct13new", 3, 213, 58)
