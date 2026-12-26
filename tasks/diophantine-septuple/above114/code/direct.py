from math import isqrt

from examples import Counter, Fraction, choose, csv, rows


def sq(x):
    return x >= 0 and isqrt(x) ** 2 == x


def hits(B, z):
    a = (*B, z)
    blocks = []
    for i, j in choose(range(7), 2):
        x, y = a[i], a[j]
        if not sq(
            (x.numerator * y.numerator + x.denominator * y.denominator)
            * x.denominator
            * y.denominator
        ):
            continue
        n = 0
        for h, f in enumerate(a):
            if h in (i, j):
                continue
            u = x.numerator * f.numerator + x.denominator * f.denominator
            v = y.numerator * f.numerator + y.denominator * f.denominator
            n += sq(u * v * x.denominator * y.denominator)
        blocks.append(n * (n - 1) // 2)
    return sum(blocks)


if __name__ == "__main__":
    data = dict(rows())
    c = Counter()
    for x in csv.DictReader(open("examples.csv")):
        i = x["id"]
        z = Fraction(x["z"])
        assert data[i] and z not in data[i] and z
        assert hits(data[i], z) == int(x["score"])
        c[x["score"]] += 1
    print("controls", c)
    print(
        "reciprocal",
        Counter(hits(B, -1 / a) for B in data.values() for a in B if -1 / a not in B),
    )
