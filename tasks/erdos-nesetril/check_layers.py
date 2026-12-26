"""Verify the finite local claims of LAYERS.md using enumerate_layers.cpp."""
from collections import Counter
from itertools import combinations
import subprocess
import sys


def require(condition, message):
    if not condition:
        raise ValueError(message)


def loss(adj, a, b):
    rest = (adj[a] | adj[b]) - {a, b}
    return 5 * len(adj[a] & adj[b]) + sum(len(adj[v] & rest) for v in rest) // 2


def model(line):
    cap, n, q, *data = map(int, line.split())
    require(0 <= cap <= 11 and 2 <= n <= 42 and q >= 1, "header")
    require(len(data) == n + 2*q, "length")
    vertices = set(range(n))
    marked = {tuple(sorted(pair)) for pair in zip(data[n::2], data[n+1::2])}
    support = set().union(*marked)
    require(len(marked) == q and support <= vertices, "marked endpoints")
    require(all(0 <= m < 2**n for m in data[:n]), "mask range")
    full = [{w for w in vertices if m >> w & 1} for m in data[:n]]
    for v, row in enumerate(full):
        require(len(row) <= 5 and v not in row and all(v in full[w] for w in row),
                "not a simple host of maximum degree five")
    # Keep only the induced graph on marked endpoints. Forgetting the other
    # incidences enlarges the class of extensions checked below.
    adj = {v: full[v] & support for v in support}
    for a, b in marked:
        require(b in adj[a] and loss(adj, a, b) <= cap, "marked edge or loss")
        seen = adj[a] | adj[b]
        require(all(x in seen or y in seen for x, y in marked), "missing conflict")
    return cap, adj, sorted(marked)


def common_bound(adj, marked, cap):
    """Bound the number of OTHER edges seeing all marked edges at once."""
    support = sorted(adj)
    space = {v: 5 - len(adj[v]) for v in support}
    adj[-1], adj[-2] = set(), set()   # two generic fresh endpoints

    def add(a, b):
        adj[a].add(b)
        adj[b].add(a)

    def undo(a, b):
        adj[a].remove(b)
        adj[b].remove(a)

    def connect(x, y, start):
        seen = adj[x] | adj[y]
        for j in range(start, len(marked)):
            a, b = marked[j]
            if a in seen or b in seen:
                continue
            for v in (a, b):
                for w in (x, y):
                    if len(adj[v]) == 5 or len(adj[w]) == 5:
                        continue
                    add(v, w)
                    ok = connect(x, y, j+1)
                    undo(v, w)
                    if ok:
                        return True
            return False
        return loss(adj, x, y) <= 11 and all(
            loss(adj, a, b) <= cap for a, b in marked)

    def possible(x, y):
        if y in adj[x]:
            return connect(x, y, 0)
        if len(adj[x]) == 5 or len(adj[y]) == 5:
            return False
        add(x, y)
        ok = connect(x, y, 0)
        undo(x, y)
        return ok

    require(not possible(-1, -2), "unbounded exterior")
    total = sum(space[x] for x in support if possible(x, -1))
    for x, y in combinations(support, 2):
        if (x, y) not in marked and possible(x, y):
            total += 1
    del adj[-1], adj[-2]
    return total


def template(adj, marked):
    # Four full vertices A, three with neighborhood A, two more pairs
    # attached to complementary halves of A and complete to each other.
    full = {v for v in adj if len(adj[v]) == 5}
    middle = {v for v in adj if adj[v] == full}
    rest = set(adj) - full - middle
    require(len(full) == 4 and len(middle) == 3 and len(rest) == 4, "24 parts")
    require(all(len(row) in (4, 5) for row in adj.values()) and
            sum(map(len, adj.values())) == 2*len(marked), "24 degrees")
    left = adj[min(rest)] & full
    right = full - left
    p = {v for v in rest if adj[v] & full == left}
    r = rest - p
    require(len(left) == len(p) == 2 and
            all(adj[v] == left | r for v in p) and
            all(adj[v] == right | p for v in r), "24 attachment")
    require(all(loss(adj, a, b) == 8 for a in full for b in middle),
            "24 tight edges")


def audit(lines):
    counts, largest, common, boundary = (Counter() for _ in range(4))
    for line in lines:
        c, adj, marked = model(line)
        counts[c] += 1
        q = len(marked)
        largest[c] = max(largest[c], q)
        if c <= 9:
            s = 11 - c
            minimum = 27 - s - s//2
            require(q >= minimum, "scan threshold")
            if q == minimum:
                value = common_bound(adj, marked, c)
                require(value < 27 + s - minimum, "possible join")
                common[c] = max(common[c], value)
        if c == 11:
            require(q >= 27 and len(adj) == 13 and
                    sum(map(len, adj.values())) == 64, "small cut")
            continue
        require(q <= c+16 and (c != 10 or q == 26), "size bound")
        if q == c+16:
            boundary[c] += 1
            if c == 8:
                template(adj, marked)
            else:
                require(c in (7, 10), "unexpected equality")
                require(any(len(adj[a]) == len(adj[b]) == 5 and
                            sum(5-len(adj[v]) for v in adj[a] | adj[b]) < 55-2*q
                            for a, b in marked), "no saturated witness")

    require([counts[i] for i in range(12)] ==
            [0, 0, 12, 85, 252, 7762, 2355, 3541, 730, 159, 45, 177],
            "record counts")
    require(boundary == {7: 48, 8: 38, 10: 45}, "equality counts")
    print("loss  records  max_size  max_common_at_threshold  equality")
    for c in range(12):
        print(c, counts[c], largest[c] or "-", common[c] if c in range(2, 10)
              else "-", boundary[c] if c < 11 else "-", sep="\t")
    print("PASS", sum(counts.values()), "local models with repetitions")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("usage: python3 check_layers.py ./enumerate_layers")
    result = subprocess.run([sys.argv[1]], stdout=subprocess.PIPE, check=True)
    audit(result.stdout.splitlines())
