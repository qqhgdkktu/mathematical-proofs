"""Classify realizable local stocks without using any reference rows as input."""

import argparse
from collections import Counter, defaultdict
from functools import cache
from itertools import accumulate, product
from math import gcd, lcm
from pathlib import Path
from typing import NamedTuple

from packing import pack, verify
from sections import inventories, layouts

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


class Mark(NamedTuple):
    sides: tuple
    tiles: tuple
    first: tuple
    second: tuple
    first_areas: tuple
    second_areas: tuple


def strips(tiles, axis, d):
    """For each open band return its interval and the ordered transverse row."""
    levels = sorted({t[axis] for t in tiles} | {d})
    for start, end in zip(levels, levels[1:]):
        row = sorted((t[1 - axis], t[2]) for t in tiles
                     if t[axis] <= start < t[axis] + t[2])
        yield (start, end), tuple(s for _, s in row)


def marks(tiles, d):
    sides = tuple(sorted(t[2] for t in tiles))
    first, second = [list(strips(tiles, axis, d)) for axis in (0, 1)]
    areas = [tuple((a, sum(s * s for s in row)) for (a, _), row in bands)
             for bands in (first, second)]
    for (i, vertical), (j, horizontal) in product(first, second):
        x, y = next((x, y) for x, y, s in tiles
                    if x <= i[0] < x + s and y <= j[0] < y + s)
        yield (x, horizontal), (y, vertical), Mark(sides, tiles, i, j, *areas)


@cache
def cross_area(first, second, line):
    """Least cross area as a new plane sweeps along the common line."""
    common = tuple(zip(accumulate(line, initial=0), line))
    levels = sorted({a for run in (first, second, common) for a, _ in run})

    def value(run, t):
        return next(v for a, v in reversed(run) if a <= t)

    return min(value(first, t) + value(second, t) - value(common, t) ** 2
               for t in levels)


def aligned(index, d):
    neighbors = defaultdict(set)
    for x, y in index:
        neighbors[x].add(y)
    for (x, y), choices in index.items():
        for z in sorted(neighbors[x] & neighbors[y]):
            if not x <= y <= z:
                continue
            center = next(s for a, s in zip(accumulate(z[1], initial=0), z[1])
                          if a == z[0])
            if 2 * z[0] + center > d:
                continue  # Reflect each axis, then permute the three labels.
            lines = x[1] + y[1] + z[1]
            for xy, yz, zx in product(choices, index[y, z], index[z, x]):
                bands = tuple((max(i[0], j[0]), min(i[1], j[1]))
                              for i, j in ((xy.first, zx.second),
                                           (yz.first, xy.second),
                                           (zx.first, yz.second)))
                if any(a >= b for a, b in bands):
                    continue
                stock = Counter(xy.sides + yz.sides + zx.sides + (center,))
                stock.subtract(lines)
                assert min(stock.values()) >= 0
                sides = tuple(sorted(stock.elements()))
                if sides[-1] + sides[-2] > d or sum(s ** 3 for s in sides) >= d ** 3:
                    continue
                if any(n > (d // s) ** 3 for n, s in enumerate(reversed(sides), 1)):
                    continue
                area = min(cross_area(xy.first_areas, zx.second_areas, x[1]),
                           cross_area(yz.first_areas, xy.second_areas, y[1]),
                           cross_area(zx.first_areas, yz.second_areas, z[1]))
                yield sides, area, bands, (yz.tiles, zx.tiles, xy.tiles)


def classify():
    records = inventories()
    d = lcm(*(record[0] for record in records))
    index = defaultdict(list)
    total = 0
    for q, *sides in sorted(records):
        for layout in layouts(q, sides):
            total += 1
            tiles = tuple(tuple(a * (d // q) for a in tile) for tile in layout)
            for x, y, mark in marks(tiles, d):
                index[x, y].append(mark)

    bounds, witnesses = {}, {}
    for sides, area, bands, planes in aligned(index, d):
        g = gcd(d, *sides)
        q = d // g
        key = (q, tuple(s // g for s in sides))
        assert area % (g * g) == 0
        bounds[key] = min(bounds.get(key, q * q), area // (g * g))
        if key in witnesses:
            continue

        def reduce_row(row):
            assert all(x % g == 0 for x in row)
            return tuple(x // g for x in row)

        result = pack(q, [[reduce_row(t) for t in plane] for plane in planes],
                      [reduce_row(band) for band in bands])
        if result is not None:
            verify(*key, *result)
            witnesses[key] = result

    print(f"{len(records)} square inventories, {total} layouts")
    print(f"{len(bounds)} aligned stocks, {len(witnesses)} realizable stocks")
    assert (len(records), total, len(bounds), len(witnesses)) == (17, 426, 100, 92)
    return records, bounds, witnesses


def summary(keys):
    families = defaultdict(list)
    for q, sides in keys:
        families[q, tuple(sorted(set(sides), reverse=True))].append(Counter(sides))
    return {f: (len(group), sum(not any(b < a for b in group) for a in group))
            for f, group in families.items()}


def rows(path):
    data = [tuple(map(int, line.split())) for line in path.read_text().splitlines()]
    assert len(set(data)) == len(data), path
    return set(data)


def compare(folder, records, bounds, witnesses):
    assert rows(folder / "fullnet.txt") == records
    stocks = {}
    for q, area, *pairs in rows(folder / "tri.txt"):
        sizes, counts = pairs[::2], pairs[1::2]
        assert len(sizes) == len(counts) and min(counts) > 0
        assert sizes == sorted(set(sizes), reverse=True)
        sides = tuple(sorted(s for s, n in zip(sizes, counts) for _ in range(n)))
        assert (q, sides) not in stocks
        stocks[q, sides] = area
    assert len(stocks) == 138 and bounds.keys() <= stocks.keys()
    assert all(0 < stocks[key] <= value for key, value in bounds.items())
    print(f"{folder} agrees on the 17 inventories and covers all 100 aligned stocks")
    better = {k for k in bounds if stocks[k] < bounds[k]}
    print(f"Stronger cross bounds on {len(better)} rows, {len(better & witnesses.keys())} realizable")
    return stocks


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare", type=Path, action="append", default=[])
    parser.add_argument("--table", action="store_true", help="print stocks and cross bounds")
    parser.add_argument("--show", action="store_true", help="print the 92 packings")
    args = parser.parse_args()
    records, bounds, witnesses = classify()
    groups = summary(witnesses)
    assert len(groups) == 18 and sum(n for _, n in groups.values()) == 51
    print("18 supports, 51 componentwise minimal realizable stocks")
    for folder in args.compare:
        stocks = compare(folder, records, bounds, witnesses)
        assert groups.keys() == summary(stocks).keys()
        assert sum(n for _, n in summary(stocks).values()) == 73
    if args.table:
        for q, sides in sorted(witnesses):
            counts = Counter(reversed(sides))
            print(q, bounds[q, sides], *(v for pair in counts.items() for v in pair))
    if args.show:
        for (q, sides), (cuts, cubes) in sorted(witnesses.items()):
            print(q, *cuts, *(v for cube in cubes for v in cube))


if __name__ == "__main__":
    main()
