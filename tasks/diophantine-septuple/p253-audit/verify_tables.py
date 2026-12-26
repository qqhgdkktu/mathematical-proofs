"""Cross-check tables and rerun finite certificates for the extra points, without PARI."""

import ast, csv, re, subprocess, sys, json
from pathlib import Path
from collections import Counter
from itertools import combinations

if not __debug__:
    raise RuntimeError("Assertions required")


def replay(filename, *args):
    result = subprocess.run(
        [sys.executable, "-B", *args], check=True, capture_output=True
    )
    assert result.stdout.splitlines() == Path(filename).read_bytes().splitlines(), (
        filename
    )
    print("match", filename, flush=True)


replay("cases.csv", "ledger.py")
replay("logs/rank-witnesses.jsonl", "survey.py")
replay("logs/rank-extra.log", "rank_extra.py")
replay("logs/rank-whole.log", "rank_whole.py")
rows = {r["id"]: r for r in csv.DictReader(open("cases.csv"))}
counts = Counter(r["assessment"] for r in rows.values())
assert counts == {
    "253 confirmed": 23,
    "unresolved here": 32,
    "two quintics": 14,
    "elliptic and quintic": 1,
    "additional rank one": 2,
}
unresolved = {s for s, r in rows.items() if r["assessment"] == "unresolved here"}
w = {(s, i): b for s, i, b, v in map(json.loads, open("logs/rank-witnesses.jsonl"))}
assert Counter(
    min(w[s, "".join(i)] for i in combinations("123456", 5)) for s in unresolved
) == {2: 3, 3: 26, 4: 3}
T = {}
N = 0
for l in Path("logs/search.log").read_text().splitlines()[1:]:
    s, i = l.split()[:2]
    L = ast.literal_eval(l.split("other ")[1])
    assert (s, i) not in T and s in unresolved
    T[s, i] = L
    N += len(L)
assert len(T) == 192 and N == 33
assert set(T) == {
    (s, "".join(i)) for s in unresolved for i in combinations("123456", 5)
}
Z = [l.split() for l in open("logs/rank-extra.log")]
assert {(r[0], r[1]) for r in Z} == {k for k, L in T.items() if L}
assert Counter(int(r[3]) for r in Z) == {3: 20, 4: 5}
assert {(r[0], r[1]) for r in Z if r[3] == r[5]} == {
    ("S0192", "12346"),
    ("S4105", "12345"),
}
assert len(open("logs/whole.log").readlines()) == 32
assert {r.split()[0] for r in open("logs/whole.log")} == unresolved
assert {
    r.split()[0] for r in open("logs/rank-whole.log") if "lower 2 upper 3" in r
} == {"S0192", "S3854", "S2379"}
print(
    "residual cases",
    len(unresolved),
    "5-factor rank witnesses",
    len(Z),
    "additional occurrences",
    N,
)
log = Path("logs/check.log").read_text()
assert log.endswith("All primary checks passed.\n")


def fmt(a):
    return ", ".join(map(str, a))


tex = Path("paired-heights.tex").read_text()
known = {}
for ln in log.splitlines():
    if ln.startswith("ROW "):
        s = ln.split()[1]
    if ln.startswith("  digit "):
        p = int(ln.split()[1])
        known[s, p] = ast.literal_eval(
            ln.split(" ", 4)[4].split(" correction vectors")[0]
        )
    if ln.startswith("PASS "):
        m = re.fullmatch(
            r"PASS (S\d+) (\[.*?\]) (\[.*?\]) (\d+) (\[.*?\]) (\[.*?\])", ln
        )
        s = m[1]
        I, P, C, B, D = map(ast.literal_eval, m.groups()[1:])
        assert "&".join([s, *I, fmt(P), str(C), fmt(B), fmt(D)]) + r"\\" in tex
        assert (
            "/".join(I) == rows[s]["factors"]
            and "/".join(map(str, P)) == rows[s]["working_primes"]
        )
assert len(re.findall("^PASS ", log, re.M)) == 14
other = {}
for ln in open("logs/cantor.log"):
    s, p, trace = ln.split(" ", 2)
    other[s, int(p)] = ast.literal_eval(trace.split("]")[0] + "]")
assert known == other and len(known) == 17
print("two-quotient table: 14 rows, 17 digit traces agree")
