"""Two rank-two Jacobians on one parameter line. The proof consumes only verified prime lists."""

from collections import defaultdict
from itertools import product
from fractions import Fraction as Q
import json
from pathlib import Path
import two_jacobians as h
import local_pair as local
from rank_screen import primes
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Enable assertions")


def grid(q, N, r):
    n = N // r
    A, B, C, D = [h.normal(h.h.mult(v, n, q), q) for v in h.J]

    def seq(first, second, inc):
        z = [first, second]
        for _ in range(2, r + 1):
            z.append(h.add(z[-1], inc, z[-2], q))
        assert z[-1] == z[0]
        return z

    row0 = seq(h.h.O, A, A)
    row1 = seq(B, C, A)
    assert row1[r - 1] == D
    return {
        (i, j): v for i in range(r) for j, v in enumerate(seq(row0[i], row1[i], B)[:-1])
    }


def images(r, q, N):
    n = N // r
    allv = grid(q, N, r)
    pts = defaultdict(list)
    for x in h.allowed(q):
        im = h.normal(h.h.mult(h.jx(x), n, q), q) if x != None else h.h.O
        pts[im].append(x)
    return (
        {k: v for k, v in allv.items() if v in pts},
        {k for k, v in allv.items() if v == h.h.O},
        pts,
    )


@lru_cache(None)
def constraints(sid, i, r, q):
    h.initialize(sid, i)
    N = h.group(q)
    assert r in primes(r + 1) + [3] and q != r and N % r == 0
    return images(r, q, N)


def presieve(sid, actions):
    viable = {}
    for i, r, qs, p in actions:
        assert (
            i in dict((s, ix) for s, ix, _, _ in json.load(open("targets.json")))[sid]
        )
        checked = sorted(set(qs + [p]))
        # A separate reduction of order prime to r rules out rational r-torsion.
        h.initialize(sid, i)
        for q in primes(300):
            if (
                q == r
                or h.disc % q == 0
                or any((t.numerator * t.denominator) % q == 0 for t in h.T)
                or not h.norm(h.V, q) * h.norm(h.L, q)
                or len({h.norm(t, q) for t in h.T}) != 6
            ):
                continue
            if h.group(q) % r:
                break
        else:
            raise ArithmeticError("No torsion witness")
        g = set(product(range(r), repeat=2))
        ker = g.copy()
        for q in checked:
            a, k, z = constraints(sid, i, r, q)
            ker.intersection_update(k)
            g.intersection_update(a)
        assert ker == {(0, 0)} and (1, 0) in g and (r - 1, 0) in g
        a, k, z = constraints(sid, i, r, p)
        allowed = {x for v in g for x in z[a[v]]}
        viable.setdefault(p, allowed.copy()).intersection_update(allowed)
        print(
            "  index",
            i,
            r,
            "orders at",
            checked,
            "surviving vectors",
            len(g),
            "target",
            p,
            len(viable[p]),
        )
    return viable


def perform(row, localdata=None):
    sid, I, actions, stages = row
    print("ROW", sid, I, flush=True)
    options = presieve(sid, actions)
    if localdata is None:
        localdata = local.search(sid, I)
    vectors = list(product(*localdata.values()))
    initial = len(vectors)
    all_deltas = []
    counts = []
    primes_used = []
    for p, qs in stages:
        h.initialize(sid, I[0])
        assert options.get(p, set(h.allowed(p))) == {0}
        info = {}
        for ix in I:
            h.initialize(sid, ix)
            info[ix] = h.measure(p)
        trial = set(range(p))
        trace = [p]
        for ix, q in qs:
            assert ix in I
            h.initialize(sid, ix)
            trial = h.sieve(p, q, info[ix][0], trial, options.get(q))
            trace.append(len(trial))
        assert 0 in trial, (sid, p, trial)
        if sid == "S1566" and p == 59:
            assert trial == {0}
            h.initialize(sid, "12345")
            n = h.group(47) // 59
            assert h.group(47) == 59 * n
            prev = h.normal(h.h.mult(h.J[0], n, 47), 47)
            options[47] = {
                x
                for x in h.allowed(47)
                if x is None or h.normal(h.h.mult(h.jx(x), n, 47), 47) == prev
            }
            assert options[47] == {0}

        def ll(q):
            return (1 - pow(q, p - 1, p * p)) // p % p

        delta = (info[I[0]][3] - info[I[1]][3]) % p
        curvature = (info[I[0]][4] - info[I[1]][4]) % p
        hits = [
            (z, t)
            for z in vectors
            for t in sorted(trial)
            if (
                sum(h.norm(u, p) * ll(q) for q, u in zip(localdata, z))
                + t * delta
                + t * t * curvature
            )
            % p
            == 0
        ]
        assert {t for z, t in hits} == {0}
        vectors = [z for z, t in hits]
        print(
            "  digit",
            p,
            trace,
            "correction vectors",
            len(vectors),
            "jets",
            list(info.values()),
            "difference",
            delta,
            flush=True,
        )
        all_deltas.append(delta)
        counts.append(len(vectors))
        primes_used.append(p)
    assert vectors == [(Q(0),) * len(localdata)] and any(all_deltas)
    print("PASS", sid, I, primes_used, initial, counts, all_deltas, flush=True)


if __name__ == "__main__":
    import sys

    for row in json.load(open("targets.json")):
        if len(sys.argv) == 1 or row[0] in sys.argv:
            perform(row)
