"""Compare the two sets of six branch points with the tables used in Paper 225."""

import csv
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
OLD = HERE.parent / "quadratic3457"
sys.path.insert(0, str(OLD))
import matches


def label(h):
    name = f"V{h}"
    with (HERE / f"v{h}/{name}.csv").open() as f:
        (row,) = csv.reader(f)
    assert row[0] == name and len(row) == 2
    return matches.tag(row[1].split())


if __name__ == "__main__":
    seen = set(matches.known(OLD / "comparison"))
    for h in (3, 7, 9, 11):
        seen.add(matches.tag(matches.read(OLD / f"v{h}/packet.json")["T"]))
    assert len(seen) == 92
    print("After adjoining V3, V7, V9 and V11 there are 92 projective classes.")
    x, y = label(13), label(15)
    assert x not in seen and y not in seen and x != y
    print("V13 and V15 give two further classes outside those tables.")
