"""Audit the derived matching index and recompute a 67-row offline subset."""

import csv
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
from census import CYCLES, count

if not __debug__:
    raise RuntimeError("Enable assertion checks")

here = Path(__file__).resolve().parent
sample = json.loads((here / "matches.json").read_text())
assert list(sample) == [f"S{i:04d}" for i in range(4388)]
assert [k for k, m in sample.items() if m is None] == ["S4133"]
allowed = {"".join(map(str, c)): set(m) for c, m in CYCLES}
assert len(allowed) == 105
records = []
hist = Counter()
families = Counter()
for label, masks in sample.items():
    if masks is None:
        continue
    for c, mask in masks.items():
        assert mask and sorted(set(mask)) == list(mask)
        assert set(map(int, mask)) <= allowed[c]
    records.append(label + " " + " ".join(c + "=" + masks[c] for c in sorted(masks)))
    hist[max(map(len, masks.values()), default=0)] += 1
    full = Counter(tuple(sorted(c)) for c, m in masks.items() if len(m) == 3)
    families[max(full.values(), default=0)] += 1
assert hist == {0: 988, 1: 2069, 2: 367, 3: 963}
assert families == {0: 3424, 1: 127, 2: 1, 3: 835}
print("maximum", sorted(hist.items()))
print("maximum full cycles on one vertex set", sorted(families.items()))
with (here.parents[1] / "unbounded/results.csv").open() as stream:
    cases = list(csv.reader(stream))[1:]
assert len(cases) == len({r[0] for r in cases}) == 67
for r in cases:
    results = count([Q(0), *map(Q, r[-6:])])
    masks = (
        None
        if results is None
        else {"".join(map(str, c)): "".join(map(str, v)) for c, v in results.items()}
    )
    assert masks == sample[r[0]]
print("Independent input for", len(cases), "rows verified")
print("fingerprint", sha256(("\n".join(records) + "\n").encode()).hexdigest())
