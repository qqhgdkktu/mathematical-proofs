"""Generate cheap sections from band widths, with no supplied grid or catalog."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement
from math import gcd


@cache
def starts(k, cap, first):
    """Counts of squares starting here that reach each of the k remaining bands."""
    result = []
    for n in range(2 if first else 1, cap + 1):
        for tail in combinations_with_replacement(range(n + 1), k - 1 - first):
            # A square starting at the left wall cannot also hit the right wall.
            result.append((n,) + tail[::-1] + (0,) * first)
    return result


def inventory(history):
    """Back-substitute in the one-dimensional kernel, using integer ratios."""
    widths = [1]
    for _, row in reversed(history[:-1]):
        head = -sum(a * x for a, x in zip(row[1:], widths))
        if head <= 0:
            return
        widths = [head] + [row[0] * x for x in widths]
        factor = gcd(*widths)
        widths = [x // factor for x in widths]
    q = sum(widths)
    sides = []
    for i, (counts, _) in enumerate(history):
        length = 0
        for w, count, later in zip(widths[i:], counts, counts[1:] + (0,)):
            length += w
            sides.extend([length] * (count - later))
    assert sum(s * s for s in sides) == q * q
    assert gcd(q, *sides) == 1
    if sum(Fraction(q, s) for s in sides) <= 47:
        yield (q, *sorted(sides, reverse=True))


def extend(matrix, scale, history, budget, live):
    """matrix / scale is the Schur complement before adding the next starts."""
    k = len(live)
    cap = min(budget - (k - 1), 6 - live[0])
    if k == 1:
        # The final scalar must vanish. All the remaining starts have span one.
        n, rem = divmod(-matrix[0][0], scale)
        if not rem and 1 <= n <= cap and live[0] + n >= 2:
            yield from inventory(history + [((n,), ())])
        return

    for counts in starts(k, cap, not history):
        occupied = [a + b for a, b in zip(live, counts)]
        if occupied[0] == occupied[1]:
            continue  # Some square must end at this internal level.
        row = [a + scale * b for a, b in zip(matrix[0], counts)]
        pivot = row[0]
        if pivot <= 0 or min(row) >= 0:
            continue
        indices = range(1, k)
        reduced = [
            [
                pivot * (matrix[i][j] + scale * counts[max(i, j)]) - row[i] * row[j]
                for j in indices
            ]
            for i in indices
        ]
        yield from extend(reduced, scale * pivot, history + [(counts, row)],
                          budget - counts[0], occupied[1:])


def inventories():
    return {
        record
        for k in range(2, 7)
        for record in extend([[-1] * k for _ in range(k)], 1, [], 12, [0] * k)
    }


def layouts(q, sides):
    """All placements of one inventory on its primitive square."""
    heights = [0] * q
    spare = Counter(sides)
    placed = []

    def fill():
        if len(placed) == len(sides):
            assert min(heights) == q
            yield tuple(placed)
            return
        y = min(heights)
        x = heights.index(y)
        for s in spare:
            if not spare[s] or x + s > q or y + s > q:
                continue
            if any(h != y for h in heights[x:x + s]):
                continue
            placed.append((x, y, s))
            spare[s] -= 1
            heights[x:x + s] = [y + s] * s
            yield from fill()
            heights[x:x + s] = [y] * s
            spare[s] += 1
            placed.pop()

    yield from fill()
