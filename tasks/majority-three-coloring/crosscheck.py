"""Independent arithmetic and separating example for the degree-73 note.

Uses exact forward probability recurrences, the rooted forest count and
each labeling of helper positions. The primary checker is imported only
to compare results. These tests are separate from the proof.
"""

from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial

import check_overlap as main


def distributions():
    # Tickets 0,1 count two equiprobable failures. Ticket 2 is a success.
    rows = [[F(1)]]
    for _ in range(73):
        old = rows[-1]
        rows.append([(2*x+y)/3 for x, y in zip(old + [0], [0] + old)])
    return rows


PMF = distributions()


@lru_cache(None)
def prob(n, t):
    return sum(PMF[n][max(t, 0):], F(0))


def danger_count():
    # Track counts of two colors by adding one vertex at a time.
    counts = {(0, 0): 1}
    for _ in range(73):
        step = Counter()
        for (i, j), n in counts.items():
            for key in [(i+1, j), (i, j+1), (i, j)]:
                step[key] += n
        counts = step
    return F(sum(n for (i, j), n in counts.items()
                 if i >= 37 and max(j, 73-i-j) >= 31), 3**73)


@lru_cache(None)
def derangements(n, c):
    # Number on n elements with c cycles and no fixed point.
    if n < 2 or c == 0:
        return int(n == c == 0)
    # Insert n into an old cycle, or place n in a new 2-cycle.
    return (n-1) * (derangements(n-1, c) + derangements(n-2, c-1))


@lru_cache(None)
def exact_cycles(g, k):
    out = Counter()
    for j in range(k+1):
        # Exactly j of the targets are cyclic. The other k-j non-roots
        # form an oriented forest on g vertices with prescribed root set.
        trees = 1 if k == j else (g-k+j)*g**(k-j-1)
        for c in range(j//2+1):
            out[c] += comb(k, j)*derangements(j, c)*trees
    assert sum(out.values()) == (g-1)**k
    return +out


def enumerate_choices(g, k):
    hist = Counter()
    for srcs in product(*[[j for j in range(g) if i != j] for i in range(k)]):
        done = set()
        cycles = 0
        for i in range(k):
            path = set()
            while i < k and i not in done and i not in path:
                path.add(i)
                i = srcs[i]
            cycles += int(i in path)
            done.update(path)
        hist[cycles] += 1
    return hist


@lru_cache(None)
def factor(limit, anchors, sizes):
    g = len(sizes)
    if g <= 1:
        return prob(sizes[0], sizes[0]-36)/3 if g else F(1)
    lam = F((200,194,190,186,182,176,172,168,164,160)[g-2],100)
    scale = (lam+2)/3
    r = 1 + 2*((lam-1)/(lam+2))**2
    # Charge all pairs. Refund the part spent on other centers.
    f = [F(1)]
    for j in range(1, g):
        f.append(f[-1] * (lam/scale) / r**(j-(limit == 4)))
    frozen = min(anchors, g)
    free = g-frozen
    mu = max((x-1)/i for i, x in enumerate(f[1:], 1))
    multiplier = F(0)
    for k in range(free+1):
        probsum = sum(n*F(limit,67)**(k-c) for c, n in exact_cycles(g,k).items())
        multiplier += comb(free,k)*mu**k*probsum
    value = min(max(f)**g, max(f)**frozen*multiplier)
    value *= r**(limit*g*(g-1)//2)
    n = 5*g-4
    for m in sizes:
        # Count failures instead of successes. Every row allows 36 failures.
        value *= max(sum(PMF[m-n][max(m-n-36+i,0):], F(0)) *
                     scale**n / (3*lam**(n-i)) for i in range(n+1))
    return value


@lru_cache(None)
def one_assignment(limit, anchors, grouping):
    v = F(1)
    support = 0
    charge = F(0)
    for sizes in grouping:
        v *= factor(limit, anchors, sizes)
        support += sum(sizes)+len(sizes)
        charge += len(sizes) + F(7 if len(sizes)==1 else 13,25)*sum(sizes)
    return 1000*v*charge*F(1003,1000)**support/3


def check_limit(limit):
    flag = int(limit == 5)
    d = 74*danger_count()*F(1003,1000)**74*F(1000,3)
    assert d == main.danger()
    all_u = Counter()
    all_t = 0
    for colors in product(range(3), repeat=7):
        all_u[tuple((73,)*colors.count(c) for c in range(3))] += 1
    u = sum(n*one_assignment(limit,1,key) for key,n in all_u.items())*comb(73,7)
    assert u == main.crowd(limit,flag)
    t = F(0)
    for r, s in product(range(6), repeat=2):
        groups = Counter()
        for colors in product(*([(0,2)]*r+[(0,1)]*s)):
            g = [[73], [72-r], [72-s]]
            for c in colors:
                g[c].append(73)
            groups[tuple(map(tuple,g))] += 1
            all_t += 1
        val = sum(n*one_assignment(limit,2,key) for key,n in groups.items())
        val *= F(73*72*3*comb(72,r)*comb(72,s), r+s+1)
        assert val == main.obstruction(limit,flag,r,s)
        t += val
    assert d+u+t == main.loads(limit,flag)[-1] < 1
    print("Cap",limit,"D, U, all 36 ordered T values and total agree exactly.",
          sum(all_u.values()),"U labels,",all_t,"T labels at one root color.")


def example():
    s = [(t, pow(t,3,73)) for t in range(73)]
    def plus(v, w):
        return tuple((a+b)%73 for a,b in zip(v,w))
    def minus(v):
        return tuple(-a%73 for a in v)
    codegrees = Counter(plus(v, minus(w)) for v in s for w in s if v!=w)
    assert max(codegrees.values()) == 2
    u = (0,0)
    roots = set()
    for v,w in combinations(s[1:],2):
        root = plus(v,w)
        if root == u:
            continue
        assert root not in roots and codegrees[root] == 2
        assert plus(root,minus(v)) == w and plus(root,minus(w)) == v
        roots.add(root)
    assert len(roots) == 2520
    assert (1*8-2*1)%73 != 0
    print("Cubic layers verified. Maximum codegree 2, repeated contacts",len(roots))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    count = 0
    for g in range(2,12):
        for k in range(g):
            hist = exact_cycles(g,k)
            if g <= 7:
                assert hist == enumerate_choices(g,k)
                count += sum(hist.values())
            for q in (F(4,67), F(5,67)):
                assert sum(n*q**(k-c) for c,n in hist.items()) == main.forest(g,k,q)
    print("Forest counts agree. Directly enumerated",count,"parent selections.")
    for m in range(67,74):
        for n in range(m-36-1, m):
            assert PMF[n][m-37] <= F(21,25)*prob(m,m-36)*sum(PMF[n][:m-36])
    for limit in (4,5):
        check_limit(limit)
    example()
    # Stress only these constants, with one extra allowed intersection.
    for cap, closed, lo in [(6, 1, 3612), (5, 0, 1712)]:
        load = main.loads(cap,closed)[-1]
        assert lo < load*1000 < lo+1
        print("Relaxed cap",cap,"closed flag",closed,"load <=",main.ceiling(load))
