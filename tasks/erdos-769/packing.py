"""Simultaneous extension of three marked square tilings to a partial packing."""

from fractions import Fraction
from itertools import combinations, product


def disjoint(a, b):
    return any(a[i] + a[3] <= b[i] or b[i] + b[3] <= a[i] for i in range(3))


def select(domains):
    """Choose one box per domain. An empty tuple is a successful empty placement."""
    if not domains:
        return ()
    j = min(range(len(domains)), key=lambda i: len(domains[i]))
    for box in domains[j]:
        rest = [[other for other in group if disjoint(box, other)]
                for i, group in enumerate(domains) if i != j]
        if all(rest):
            tail = select(rest)
            if tail is not None:
                return (box,) + tail
    return None


def reconstruct(planes, bands):
    """The plane normal to a records coordinates b, c in cyclic order."""
    joined = {}
    free = []
    for a, plane in enumerate(planes):
        b, c = (a + 1) % 3, (a + 2) % 3
        for x, y, s in plane:
            hit_b = x <= bands[b][0] < x + s
            hit_c = y <= bands[c][0] < y + s
            # A common line is keyed by its varying axis, start and length.
            # The two incident planes supply the other two coordinates.
            if hit_b:
                joined.setdefault((c, y, s), {})[b] = x
            if hit_c:
                joined.setdefault((b, x, s), {})[c] = y
            if not hit_b and not hit_c:
                tile = [None, None, None, s]
                tile[b], tile[c] = x, y
                free.append((a, tile))

    fixed = set()
    for (axis, start, s), coords in joined.items():
        assert len(coords) == 2 and axis not in coords
        coords[axis] = start
        fixed.add((coords[0], coords[1], coords[2], s))
    assert all(disjoint(a, b) for a, b in combinations(fixed, 2))
    return fixed, free


def pack(q, planes, bands):
    fixed, free = reconstruct(planes, bands)
    # Each cut index t denotes the point t + 1/2.
    for cuts in product(*(range(low, high) for low, high in bands)):
        domains = []
        for axis, tile in free:
            t, s = cuts[axis], tile[3]
            choices = []
            for start in range(max(0, t + 1 - s), min(q - s, t) + 1):
                tile[axis] = start
                if all(disjoint(tile, other) for other in fixed):
                    choices.append(tuple(tile))
            if not choices:
                break
            domains.append(choices)
        else:
            completion = select(domains)
            if completion is not None:
                return cuts, tuple(sorted((*fixed, *completion)))
    return None


def verify(q, sides, cuts, cubes):
    """Check a certificate directly, without its marked tilings or search history."""
    assert tuple(sorted(c[3] for c in cubes)) == sides
    assert all(0 <= t < q for t in cuts)
    assert sum(s ** 3 for s in sides) < q ** 3
    for cube in cubes:
        s = cube[3]
        assert s > 0 and all(0 <= x <= q - s for x in cube[:3])
        assert any(x <= t < x + s for x, t in zip(cube, cuts))
    for a, b in combinations(cubes, 2):
        assert min(min(a[i] + a[3], b[i] + b[3]) - max(a[i], b[i])
                   for i in range(3)) <= 0
    for axis, t in enumerate(cuts):
        cut = [c[3] for c in cubes if c[axis] <= t < c[axis] + c[3]]
        assert sum(s ** 2 for s in cut) == q ** 2
        assert sum(Fraction(q, s) for s in cut) <= 47
