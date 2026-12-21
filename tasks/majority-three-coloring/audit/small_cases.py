"""Check the capacity argument on small test systems with shared neighbors."""

from itertools import product, combinations
from fractions import Fraction as R
from math import comb, lcm
from collections import Counter
import random
from argparse import ArgumentParser

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

parser = ArgumentParser(description=__doc__)
parser.add_argument(
    "--local",
    action="store_true",
    help="Use only earlier neighbors in each conflict graph",
)
local = parser.parse_args().local


def check(T, K, L, h, S, cert):
    n = len(T)
    U = sorted(S)
    d = lcm(*range(1, 2 * h + 2))
    ns = 0
    ok = 0
    done = 0
    double = 0
    totals = [0] * n
    for a in product(*L):
        ns += 1
        B = {x for x in U if sum(a[y] == a[x] for y in T[x]) > K[x]}
        if not B:
            continue
        C = {}
        danger = False
        for x in B:
            C[x] = {}
            for c in set(L[x]) - {a[x]}:
                danger |= sum(a[y] == c for y in T[x]) + h - 1 > K[x]
                C[x][c] = min(
                    [h]
                    + [
                        max(0, K[y] - sum(a[z] == c for z in T[y]))
                        for y in U
                        if x in T[y] and a[y] == c
                    ]
                )
            totals[x] += d // (1 + sum(C[x].values()))
        if danger:
            continue
        if local:
            A = {x: {x} for x in B}
            for y in U:
                H = ({y} | set(T[y])) & B
                for x in H:
                    A[x] |= H
        else:
            A = {x: B for x in B}
        if any(sum(d // (1 + sum(C[v].values())) for v in H) >= d for H in A.values()):
            continue
        ok += 1
        double += int(len(B) >= 2)
        order = sorted(B, key=lambda x: (sum(C[x].values()), -x))
        b = list(a)

        # Fix the tie order and try every eligible alternative at each move.
        def dfs(i):
            nonlocal done
            if i == len(B):
                done += 1
                assert all(sum(b[z] == b[y] for z in T[y]) <= K[y] for y in U)
                return
            x = order[i]
            eligible = [
                c
                for c in C[x]
                if sum(b[z] == c for z in order[:i] if z in A[x]) < C[x][c]
            ]
            assert eligible
            for c in eligible:
                b[x] = c
                dfs(i + 1)
            b[x] = a[x]

        dfs(0)
    # Compare exact expected scores to the product estimate for each center.
    for x in U:

        def tail(n, u):
            return R(
                sum(comb(n, i) * 2 ** (n - i) for i in range(max(0, u), n + 1)), 3**n
            )

        F = [0]
        for t in range(h):
            f = R(1)
            for y in U:
                if x in T[y]:
                    f *= 1 - tail(len(T[y]) - 1, K[y] - t) / 3
            F.append(1 - f)
        F.append(1)
        p = [y - x for x, y in zip(F, F[1:])]
        rhs = tail(len(T[x]), K[x] + 1) * sum(
            z * w * R(1, 1 + i + j) for i, z in enumerate(p) for j, w in enumerate(p)
        )
        assert R(totals[x], d * ns) <= rhs
    cert.update(
        graph_cases=1, draws=ns, nonempty_repairs=ok, branches=done, multiple=double
    )


t = Counter()
for n, k, h in [(4, 2, 1), (4, 2, 2), (5, 3, 1), (5, 3, 2)]:
    for T in product(
        *(combinations([i for i in range(n) if i != x], k) for x in range(n))
    ):
        for L in [[(0, 1, 2)] * n, [(i % 2, (i % 3) + 2, 6) for i in range(n)]]:
            check(T, [k // 2] * n, L, h, range(n), t)
    print(n, k, h, t, flush=True)
rng = random.Random(137)
for u in range(120):
    n = 7
    T = [
        rng.sample([i for i in range(n) if i != x], rng.randint(2, n - 1))
        for x in range(n)
    ]
    K = [len(j) // 2 for j in T]
    L = [rng.sample(range(3 + u % 4), 3) for x in range(n)]
    check(T, K, L, 1 + u % 3, rng.sample(range(n), rng.randint(2, n)), t)
print(t)
