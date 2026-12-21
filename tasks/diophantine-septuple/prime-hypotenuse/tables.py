"""Generate two views of the certified rows, without treating missing flags as positive ranks."""

import csv
import sys
from collections import Counter
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without -O")


def make(source, dest):
    with open(source) as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == len({r["w"] for r in rows}) == 1460
    excluded = [
        r for r in rows if any(r["zero_" + t] == "1" for t in ("CD", "plus", "minus"))
    ]
    joint = [r for r in rows if r["zero_plus"] == r["zero_minus"] == "1"]
    assert len(excluded) == 1012 and len(joint) == 75
    assert Counter(int(r["d4"]) for r in joint) == {2: 28, 4: 41, 6: 6}
    assert sum(r["d4"] == "2" for r in excluded) == 510
    assert sum(r["zero_CD"] == "1" for r in joint) == 34
    assert {r["w"] for r in joint if r["d4"] == r["d_plus"] == r["d_minus"] == "2"} == {
        "5"
    }
    for name, subset in [("excluded", excluded), ("joint", joint)]:
        with (Path(dest) / (name + ".csv")).open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(subset)
        print(name, len(subset))


if __name__ == "__main__":
    make(sys.argv[1], sys.argv[2])
