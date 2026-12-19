"""Match the exact finite data embedded in Coverage.lean to both tables."""

from ast import literal_eval
import csv
from pathlib import Path
import re

base = Path(__file__).resolve().parent


def coefficients(poly):
    ans = [0] * 4
    for term in poly.split(" + "):
        m = re.fullmatch(r"(?:(\d+)\*)?n(?:\^([23]))?", term)
        if m is None:
            ans[0] = int(term)
        else:
            ans[int(m[2] or 1)] = int(m[1] or 1)
    return list(reversed(ans))


def label(i, j, k):
    if i != 0:
        j = 6 - i - j
    return 3 * (j - 1) + k


def tables():
    primary = {}
    for line in (base / "results/primary_sage.log").read_text().splitlines()[:-1]:
        m = re.fullmatch(r"(\d)(\d) k=(\d) h=(\d)\+8n (.+) (\[.*\])", line)
        i, j, k, b = map(int, m.group(1, 2, 3, 4))
        key = label(i, j, k), b
        entry = coefficients(m[5]), literal_eval(m[6])
        assert primary.setdefault(key, entry) == entry
    with (base / "exceptions.csv").open() as stream:
        cases = list(csv.reader(stream))[1:]
    large = {}
    for row in cases:
        p, h, i, j, k, M, N, a, b, c = map(int, row)
        key = label(i, j, k), h
        assert large.setdefault(key, (p, M, a, b, c)) == (p, M, a, b, c)
    assert len(primary) == 18 and len(large) == 31 and len(cases) == 62
    smallrows = [
        f"⟨{i}, {b}, {a}, {z}, {c}, {d}, {roots}⟩"
        for (i, b), ((a, z, c, d), roots) in sorted(primary.items())
    ]
    largerows = [
        f"⟨{i}, {h}, {p}, {M}, {a}, {b}, {c}⟩"
        for (i, h), (p, M, a, b, c) in sorted(large.items())
    ]
    return (
        "def primary : List Test := [\n  "
        + ",\n  ".join(smallrows)
        + "]\n\ndef extra : List Cubic := [\n  "
        + ",\n  ".join(largerows)
        + "]\n"
    )


if __name__ == "__main__":
    assert tables() in (base / "Coverage.lean").read_text()
    print("18 + 31 polynomial rows agree with both complementary labels")
