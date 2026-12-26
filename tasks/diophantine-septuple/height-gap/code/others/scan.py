"""Reproducible bounded search in original, minimal and branch-shifted coordinates."""

import os, sys, time, json, csv, ast
from pathlib import Path

src = Path(sys.argv[1]).resolve()
os.chdir(src)
sys.path.insert(0, str(src))
from search_points import p, rows, prod, x, Q, isqrt, combinations
import rank_extra
import rank_whole

sid = ["S1007", "S3237"]
others = [
    r["id"]
    for r in csv.DictReader(open("cases.csv"))
    if r["assessment"] == "unresolved here"
    and r["id"] != "S0836"
    and r["id"] not in sid
]
allids = sid + others
known = {
    (l.split()[0], l.split()[1]): set(map(Q, ast.literal_eval(l.split("other ")[1])))
    for l in open("logs/search.log")
    if "other " in l
}
known.update(
    {
        (l.split()[0], "123456"): set(
            map(Q, ast.literal_eval(l.split("extra ")[1].split(" nonzero")[0]))
        )
        for l in open("logs/whole.log")
    }
)


def test(z):
    return (
        z >= 0
        and isqrt(z.numerator * z.denominator) ** 2 == z.numerator * z.denominator
    )


def check(s, I, H, mode):
    T = rows[s]
    S = [T[int(i) - 1] for i in I]
    branch = None
    B = S
    if mode.startswith("branch"):
        branch = S[int(mode[-1])]
        B = [t - branch for t in S + [Q(0)] * (len(S) == 5) if t != branch]
    f = prod(t.denominator * (t.denominator + t.numerator * x) for t in B)
    if mode == "orig":
        M = (1, 0, 0, 1)
    else:
        f, m = p(f"v=0; Q=hyperellminimalmodel({f},&v); [Q,v[2]]")
        M = tuple(int(m[i, j]) for i in range(2) for j in range(2))
        f = 4 * f[0] + f[1] ** 2
        if f.poldegree() == 6:
            if f.polcoef(0) == 0:
                f = sum(f.polcoef(i) * x ** (6 - i) for i in range(1, 7))
                M = (M[1], M[0], M[3], M[2])
            else:
                print(s, I, mode, "skip unshifted degree six", flush=True)
                return
    a, b, c, d = M
    if branch:
        c, d = c - branch * a, d - branch * b

    def conv(t):
        return (a * t + b) / (c * t + d) if c * t + d else None

    raw = {conv(Q(str(pt[0]))) for pt in p.hyperellratpoints(f, H)} - {None}
    expect = {Q(0)} | {-1 / t for t in S} | (set(T) - set(S))
    for u in raw:
        assert test(prod(1 + t * u for t in S))

    def should(u):
        if a - c * u == 0:
            return False
        t = (d * u - b) / (a - c * u)
        return max(abs(t.numerator), t.denominator) < H

    assert {u for u in expect | known[s, I] if should(u)} <= raw, (s, I, mode)
    new = raw - expect - known[s, I]
    allsix = [u for u in raw if u and u not in T and all(test(1 + t * u) for t in T)]
    print(
        s,
        I,
        mode,
        H,
        "M",
        *(str(z) for z in [a, b, c, d]),
        "raw",
        len(raw),
        "new",
        *map(str, sorted(new)),
        "seventh",
        *map(str, allsix),
        flush=True,
    )
    if new and not allsix:
        known[s, I] |= new
        if len(I) == 5:
            rank_extra.test(s, I, sorted(known[s, I]))
        else:
            rank_whole.test(s, sorted(known[s, I]))
    assert not allsix


if __name__ == "__main__":
    print("PARI", p("version()"), flush=True)
    for ids, H, mode in (
        [(sid, 2000000, "orig"), (sid, 1500000, "min")]
        + [(sid, 350000, "branch" + str(i)) for i in range(5)]
        + [(others, 400000, "min"), (others, 300000, "branch0")]
    ):
        for s in ids:
            for I in ["".join(v) for v in combinations("123456", 5)] + ["123456"]:
                if len(I) == 5 or mode.startswith("branch"):
                    check(s, I, H, mode)
