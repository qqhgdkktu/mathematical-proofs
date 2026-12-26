"""Finite minimization over signs. Run with python3 -B second.py (no packages)."""
from itertools import combinations


def alternatives(S, outside, zero_pair, allow_regular):
    # States are (sign R, sign phi). For R<0 the latter plays no role.
    singular = zero_pair and not set(outside).intersection(zero_pair)
    states = [(1, -1), (1, 1)]
    if not singular:
        states += [(-1, None)]
    if allow_regular:
        states += [(0, 0)] if singular else [(0, -1), (0, 1)]

    for r, phi in states:
        def label(t):
            if r < 0:
                return 0
            sign = -1 if t == S[0] and t < 0 else 1 if t == S[-1] and t > 0 else phi
            return (1 + r) * sign

        total = 0
        for x, y in combinations(S, 2):
            cuts = sorted((set(S) - {x, y}) | {0})
            d, e = outside
            if (not any(d < t < e for t in cuts)
                    and sum(t < d for t in cuts) % 2 == 0):
                continue
            usable = all(cuts[0] < t < cuts[-1] or t < S[0] or S[-1] < t
                         for t in outside)
            if label(x) == label(y) or (r != 0 and usable):
                total += 1
        yield total, r, {t: label(t) for t in S}


def compatible(first, second, x, y):
    """The first five-set contains x, the second y, with x < y."""
    _, r, labels = first
    _, s, other = second
    a, b = labels[x], other[y]
    return a < b or (a == b and (abs(a) == 2 or r == s == -1))


def minimum(j, edge, regular):
    V = tuple(t for t in range(-j, 8-j) if t)
    zero_pair = (V[0], V[-1]) if edge else ()
    # Group variables by omitted pairs. Earlier choices filter later domains.
    pairs = list(combinations(V, 2))
    options = []
    for pair in pairs:
        S = tuple(t for t in V if t not in pair)
        choices = alternatives(S, pair, zero_pair, regular)
        options.append(sorted(choices, key=lambda a: a[0]))

    # For i < k sharing an omitted vertex, S_i contains the larger swapped
    # value y and S_k the smaller x because pairs are lexicographically sorted.
    forward = [[] for _ in pairs]
    for i, k in combinations(range(len(pairs)), 2):
        p, q = map(set, (pairs[i], pairs[k]))
        if not p.isdisjoint(q):
            x, = p - q
            y, = q - p
            assert x < y
            forward[i].append((k, x, y))

    # A lower bound ignores constraints between the remaining five-sets.
    best = 211  # 21 five-sets with at most ten contributing pairs each
    def search(i, domains, paid, picks=()):
        nonlocal best
        if i == len(pairs):
            extra = 0
            for U in (V,V[::-1]):
                if U[1]*U[0] < 0:
                    continue
                for y in U[2:]:
                    group = [t for t in U[2:] if t != y]
                    # Skip first if it has the sign of the fixed extreme.
                    # Skip last when y is the opposite extreme.
                    start = int(group[0]*U[0] > 0)
                    end = 4-int(y == U[-1] and group[-1]*U[0] < 0)
                    block = [picks[pairs.index(tuple(sorted((U[1],t))))]
                             for t in group[start:end]]
                    missing = sum(r>0 and labels[U[0]]!=labels[y]
                                  for _,r,labels in block)
                    extra += max(0, missing-2)
            best = min(best, paid + extra)
            return
        tail = sum(row[0][0] for row in domains[i+1:])
        for choice in domains[i]:
            subtotal = paid + choice[0]
            if subtotal + tail >= best:
                break  # filtering preserves nondecreasing cost order
            child = domains.copy()
            for k, x, y in forward[i]:
                child[k] = [other for other in domains[k]
                            if compatible(other, choice, x, y)]
                if not child[k]:
                    break
            else:
                search(i+1, child, subtotal, picks+(choice,))

    search(0, options, 0)
    return best if best < 211 else None


if __name__ == '__main__':
    print('negative_count zero_edge minimum minimum_without_regular')
    for j in range(4):
        for edge in range(1 + int(j > 0)):
            print(j, edge, minimum(j, edge, True), minimum(j, edge, False), flush=True)
