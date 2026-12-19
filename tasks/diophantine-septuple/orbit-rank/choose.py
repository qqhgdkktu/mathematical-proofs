"""Curves to try in a 2-power descent. This does not compute ranks."""

from argparse import ArgumentParser

# Each row gives the pair and orbit shift for the oriented index h = 1 mod 4.
TABLE = {1: ("03", 1), 5: ("02", 2), 9: ("02", 1)}
EXTRA = {1: (17, 29, 41), 2: (1, 13, 25)}
MATE = {"01": "23", "02": "13", "03": "12"}


def select(h):
    if abs(h) < 3 or h % 2 == 0:
        raise ValueError("use an odd index of absolute value at least three")
    h = h if h % 4 == 1 else -h
    primary = TABLE[h % 12]
    extra = [("01", k) for k, row in EXTRA.items() if h % 48 in row]
    return h, [primary, *extra], ("01", primary[1])


def labels(pair, k):
    return f"B_{{{pair},{k}}} and B_{{{MATE[pair]},{k}}}"


def check():
    from parity_check import outer, val, red

    for h in range(3, 51, 2):
        a, odd, even = select(h)
        assert select(-h) == (a, odd, even)
        assert a % 4 == 1 and abs(a) == h
        pair, k = odd[0]
        u = outer(a)[k]
        assert val(u) == 5 if pair == "03" else val(u) >= 6
        assert even == ("01", k) and even not in odd
        for label in (1, 2):
            v = outer(a)[label]
            assert (("01", label) in odd) == (val(v) == -2 and red(4 * v, 32) != 17)
    for h in [0, 1, -1, 2, -4, 1024]:
        try:
            select(h)
        except ValueError:
            continue
        raise AssertionError(h)
    assert ("01", 2) in select(13)[1]
    print("Both orientations of 24 odd representatives and six invalid inputs passed.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("h", nargs="?", type=int)
    group.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.check:
        if not __debug__:
            raise RuntimeError("Enable assertion checks.")
        check()
    else:
        try:
            a, odd, even = select(args.h)
        except ValueError as exc:
            parser.error(str(exc))
        print(f"Oriented index {a}. All labels below use this sign.")
        for candidate in odd:
            print("Odd descent bound:", labels(*candidate))
        print("Even descent bound:", labels(*even))
        print("This is a shortlist. Actual ranks require separate upper bounds.")
