"""Generate the congruence tables used for the last divisor test."""

from input_row import A, isqrt, lcm, prod

q = lcm(*(x.denominator for x in A))
B = (0,) + tuple(int(x * q) for x in A)
D = B[4] - B[3]


def shifts():
    out = [1]
    for p, h in [(3, 3), (13, 4), (41, 2), (47, 2), (1289, 2)]:
        out = [v * p**i for v in out for i in range(h + 1)]
    assert len(set(out)) == 540 and max(out) == D and D == 4757802798233010123
    return sorted(out)


def masks():
    for p in range(7, 321, 2):
        if any(p % d == 0 for d in range(2, isqrt(p) + 1)) or D % p == 0:
            continue
        sq = {x * x % p for x in range(p)}
        allowed = [0] * p
        for v in range(1, p):
            w = (v + D * D * pow(v, -1, p) - 2 * (B[4] + B[3])) % p
            allowed[v] = int(all((w + 4 * b) * v % p in sq for b in B))
        yield [p, *allowed]


def check():
    assert prod([4, 9, 125, 11, 2197, 41, 2209, 1661521]) == q
    assert [next(b % p for b in B if b % p) for p in (3, 5, 11, 13, 41, 47, 1289)]
    for p, sign in zip((3, 5, 11, 13, 41, 47, 1289), (-1, -1, -1, -1, -1, 1, 1)):
        assert all(not b % p or pow(b, (p - 1) // 2, p) == sign % p for b in B)
    sq = {j * j % 32 for j in range(32)}
    assert {
        u % 8
        for u in range(1, 32, 2)
        for y in range(0, 32, 2)
        if all((y * y + u * b) % 32 in sq for b in B)
    } == {5}
    for p, sgn in zip(
        (7, 17, 23, 29, 73, 79, 83, 103, 263), (1, 1, -1, -1, -1, -1, -1, -1, -1)
    ):
        sq = {i * i % p for i in range(p)}
        signs = {
            pow(j, (p - 1) // 2, p)
            for j in range(1, p)
            if any(all((v + b * j) % p in sq for b in B) for v in sq)
        }
        assert signs == {sgn % p}


if __name__ == "__main__":
    check()
    print(*shifts())
    for row in masks():
        print(*row)
