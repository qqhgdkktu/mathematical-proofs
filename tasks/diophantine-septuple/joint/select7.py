"""Evaluate the seven groups on one input of seven nonzero rational numbers."""
from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations
from math import isqrt


def regular(values):
    l, a, b, c, h = values
    phi = a+b+c+(2+l*h)*a*b*c-l-h
    return phi**2 == 4*(1+l*h)*(1+a*b)*(1+a*c)*(1+b*c)


def square(x):
    return (x >= 0 and isqrt(x.numerator)**2 == x.numerator
            and isqrt(x.denominator)**2 == x.denominator)


def evaluate(entries):
    u = sorted(map(Fraction, entries))
    if len(u) != 7 or len(set(u)) != 7 or not all(u):
        raise ValueError("seven distinct nonzero rationals required")
    if u[4] < 0:
        u = [-v for v in reversed(u)]
    if u[0]*u[-1] < -1:
        raise ValueError("negative 1 + u1*u7 excludes the input before selection")

    def get(code):
        return tuple(u[int(i)-1] for i in code)

    low = "1256" if regular(get("12357")) else "1246"
    high = "6713" if regular(get("23567")) else "6714"
    out = {}
    for code in ("4625", "2547", "3625", "3417", "3517", low, high):
        x, y, d, e = get(code)
        out[code] = (1+x*y, (1+x*d)*(1+y*d), (1+x*e)*(1+y*e))
    passed = all(square(z) for values in out.values() for z in values)
    failed = [(i+1, j+1) for i, j in combinations(range(7), 2)
              if not square(1+u[i]*u[j])]
    if passed != (not failed):
        raise ArithmeticError("the seven groups disagree with direct testing")
    return u, out, failed


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('entries', nargs=7, help="integer or fraction; put -- before negatives")
    args = parser.parse_args()
    try:
        u, out, failures = evaluate(args.entries)
    except (ValueError, ZeroDivisionError) as err:
        parser.error(str(err))
    print("ordered entries", *u)
    for code, values in out.items():
        print(code[:2]+'|'+code[2:], *values, 'pass' if all(map(square, values)) else 'fail')
    print("failed pairs", ' '.join(f'{i}{j}' for i, j in failures) or 'none')
