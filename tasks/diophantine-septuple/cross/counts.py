"""Minimum number of certified markings in the finite relaxation, Python 3.10+."""
from itertools import combinations as choose
from math import prod

# 0 is negative R. ±2 are positive R. ±1 and 3 are regular.
# Except for 0 and 3, the sign codes the sign of Phi; 3 has Phi=0.
REGULAR = {-1, 1, 3}


def labels(S, state):
    if state == 0:
        return dict.fromkeys(S, 0)
    mag = 1 if state in REGULAR else 2
    result = dict.fromkeys(S, 0 if state == 3 else state)
    if S[0] < 0:
        result[S[0]] = -mag
    if S[-1] > 0:
        result[S[-1]] = mag
    return result


def marks(B, S, state):
    d, e = sorted(set(B).difference(S))
    lab = labels(S, state)
    for x, y in choose(S, 2):
        cuts = (set(S) - {x, y}) | {0}
        if not any(d < r < e for r in cuts) and prod(d-r for r in cuts) > 0:
            continue
        outside = all(min(cuts) < t < max(cuts) or t < S[0] or t > S[-1]
                      for t in (d, e))
        if lab[x] == lab[y] or (state not in REGULAR and outside):
            yield x, y, d, e


def minimum(j, edge, allow):
    B = tuple(v for v in range(-j, 8-j) if v)
    sets = list(choose(B, 5))
    options, signs, cost = [], [], []
    for S in sets:
        special = edge and S[0] == B[0] and S[-1] == B[-1]
        states = (-2, 3, 2) if special else (-2, -1, 0, 1, 2)
        row = [a for a in states if allow or a not in REGULAR]
        options.append(row)
        signs.append({a: labels(S, a) for a in row})
        cost.append({a: len(list(marks(B, S, a))) for a in row})

    adj = [{} for _ in sets]
    for i, k in choose(range(21), 2):
        if len(set(sets[i]).intersection(sets[k])) != 4:
            continue
        x, = set(sets[i]) - set(sets[k])
        y, = set(sets[k]) - set(sets[i])
        assert x < y
        pairs = set()
        for a in options[i]:
            for b in options[k]:
                p, q = signs[i][a][x], signs[k][b][y]
                if p < q or (p == q and (abs(p) == 2 or a == b == 0)):
                    pairs.add((a, b))
        adj[i][k] = pairs
        adj[k][i] = {(b, a) for a, b in pairs}
    assert sum(map(len, adj)) == 210  # 105 undirected comparisons

    # The reflected order keeps the original labels of the entries.
    # A block holds markings with fixed pair x,y and fixed unused d.
    blocks = []
    used = set()
    for sign in (-1, 1):
        order = sorted(B, key=lambda a: sign*a)
        x,d = order[:2]
        if sign*d >= 0:
            continue
        for y in order[2:]:
            pool = [v for v in order[2:] if v != y]
            eligible = pool.copy()
            if sign*pool[0] < 0:
                eligible.remove(pool[0])  # fix the right endpoint of the arc
            if y == order[-1] and sign*pool[-1] > 0:
                eligible.remove(pool[-1])  # avoid a second possible FG collision
            if len(eligible) <= 2:
                continue
            block = []
            for e in eligible:
                S = tuple(z for z in B if z not in (d,e))
                k = sets.index(S)
                pair = tuple(sorted((x,y))) + tuple(sorted((d,e)))
                assert pair not in used
                used.add(pair)
                missing = set()
                for state in options[k]:
                    if abs(state)==2 and signs[k][state][x]!=signs[k][state][y]:
                        assert pair not in set(marks(B,S,state))
                        missing.add(state)
                block.append((k,missing))
            blocks.append(block)

    def gain(row):
        return sum(max(0, sum(row[k] in states for k,states in block)-2)
                   for block in blocks)

    best, witness = 211, None

    def search(domains):
        nonlocal best, witness
        bound = sum(min(cost[i][a] for a in row)
                    for i, row in enumerate(domains))
        if bound >= best:
            return
        free = [i for i, row in enumerate(domains) if len(row) > 1]
        if not free:
            v = tuple(row[0] for row in domains)
            assert all((v[i], v[k]) in ok for i, edges in enumerate(adj)
                       for k, ok in edges.items())
            if bound+gain(v)<best:
                best, witness = bound+gain(v), v
            return
        i = min(free, key=lambda t: (len(domains[t]),
                                     -sum(k in free for k in adj[t])))
        for a in sorted(domains[i], key=cost[i].get):
            child = domains.copy()
            child[i] = [a]
            queue = [i]
            while queue:
                u = queue.pop()
                for v, ok in adj[u].items():
                    row = [b for b in child[v]
                           if any((p, b) in ok for p in child[u])]
                    if not row:
                        break
                    if row != child[v]:
                        child[v] = row
                        queue.append(v)
                else:
                    continue
                break
            else:
                search(child)

    search(options)
    assert witness is not None
    return best, witness


if __name__ == '__main__':
    print("negative_count zero_edge allow_regular minimum states_in_lexicographic_order")
    for j in range(4):
        for edge in range(1 + int(j > 0)):
            for allow in (True, False):
                best, v = minimum(j, edge, allow)
                print(j, edge, int(allow), best, *v, flush=True)
