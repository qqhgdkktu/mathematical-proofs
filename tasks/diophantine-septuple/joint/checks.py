"""Small exact checks for the seven markings. Run from this directory."""
from fractions import Fraction as Q
from itertools import combinations as choose, product
from math import isqrt, prod
from pathlib import Path
from counts import marks, labels

FIXED = ("4625", "2547", "3625", "3417", "3517")
LOW = ("1246", "1256")
HIGH = ("6714", "6713")
V = set(range(1, 8))
EDGES = set(choose(sorted(V), 2))


def edge(a, b):
    return min(a, b), max(a, b)


def graph():
    for low, high in product(LOW, HIGH):
        roots, links = set(), []
        for mark in (*FIXED, low, high):
            x, y, d, e = map(int, mark)
            roots.add((x, y))
            links += [(edge(x, i), edge(y, i)) for i in (d, e)]
        seen = roots.copy()
        while True:
            new = seen.copy()
            for u, v in links:
                if u in seen and u != (1, 7):
                    new.add(v)
                if v in seen and v != (1, 7):
                    new.add(u)
            if new == seen:
                break
            seen = new
        assert seen == EDGES and len(roots) == 7 and len(links) == 14
        assert sum((1, 7) in pair for pair in links) == 1
        print(low, high, "recovered", len(seen), "edges without division by q17")


def sign(x):
    return int(x > 0) - int(x < 0)


def R(S):
    return (sum(S)-prod(S))**2 - 4*(1+sum(prod(c) for n in (2, 4)
                                           for c in choose(S, n)))


def partial(t, A):
    # Derivative in coordinate t with the remaining four entries fixed.
    return (2*(sum(A) + (1-prod(A))*t)*(1-prod(A))
            - 4*(sum(A) + sum(prod(v) for v in choose(A, 3))))


def identities():
    # Degree at most four separately in each variable after writing u_z^2
    # as a product. The grid verifies the polynomial identities by interpolation.
    for a, b, c, x, y in product(range(-2, 3), repeat=5):
        S = (a, b, c, x, y)
        s, t, k = a+b+c, a*b+b*c+a*c, a*b*c
        D = (1+a*b)*(1+a*c)*(1+b*c)
        U = lambda z: (1+a*z)*(1+b*z)*(1+c*z)
        r = R(S)
        phi = s + (2+x*y)*k - x - y
        assert r == phi**2 - 4*(1+x*y)*D
        J = 2+s*(x+y)+2*t*x*y+k*x*y*(x+y)-(x-y)**2
        dx, dy = partial(x, S[:3]+(y,)), partial(y, S[:3]+(x,))
        assert J*J - 4*U(x)*U(y) == (x-y)**2*r
        assert dx*dy == 8*D*J + 4*(1-k*x)*(1-k*y)*r
        assert dx**2 == 4*(1-k*y)**2*r + 16*D*U(y)
    print("four polynomial identities on 5^5 interpolation grid points")


def state(S):
    l, a, b, c, h = S
    phi = a+b+c+(2+l*h)*a*b*c-l-h
    r = R(S)
    if r < 0:
        return 0
    q = sign(phi)*(1+sign(r)) if phi else 3
    for z, label in labels(S, q).items():
        assert sign(label) == sign(partial(z, tuple(t for t in S if t != z)))
    return q


def square(x):
    n = x.numerator*x.denominator
    return n >= 0 and isqrt(n)**2 == n


def accepts(m):
    x, y, d, e = m
    return (square(1+x*y) and square((1+x*d)*(1+y*d))
            and square((1+x*e)*(1+y*e)))


def example(B):
    assert B[4] > 0 and len(set(B)) == 7 and min(1+x*y for x,y in choose(B,2)) >= 0
    selected, old, interior = set(), set(), set()
    for S in choose(B, 5):
        selected.update(marks(B, S, state(S)))
        d, e = sorted(set(B)-set(S))
        for x,y in choose(S, 2):
            cuts = (set(S)-{x,y}) | {0}
            if min(cuts) < x < y < max(cuts):
                interior.add((x,y,d,e))
                if any(d < v < e for v in cuts) or prod(d-v for v in cuts) < 0:
                    old.add((x,y,d,e))
    assert old <= selected
    def read(code):
        return tuple(B[int(i)-1] for i in code)
    low = LOW[R(read("12357")) == 0]
    high = HIGH[R(read("23567")) == 0]
    seven = {read(code) for code in (*FIXED, low, high)}
    assert seven <= selected
    assert all(map(accepts, seven)) == all(square(1+x*y) for x,y in choose(B,2))
    return [(len(p), sum(not accepts(m) for m in p)) for p in (interior,old,selected,seven)]


def controls():
    B = tuple(map(Q, ("-19961343/78775960 -411840/1969399 23715/29896 "
                       "71003/63240 36890/11211 104321672/29540985 29896/7905").split()))
    bad = [1+x*y for x, y in choose(B, 2) if not square(1+x*y)]
    assert bad == [1+B[0]*B[1]] == [Q(4084054408729, 3878532421201)]
    result = example(B)
    print("S2725/S2726 failed edge q12 =", bad[0])
    print("(total, failed) for interior, old, new, chosen seven:", result)
    assert result == [(66,0), (53,0), (144,24), (7,1)]
    special = tuple(map(Q, "-1 -1/2 -1/3 5/7 1".split()))
    assert R(special) == 0 and state(special) == 3
    for mid in choose(tuple(map(Q, "-2/3 -1/2 -1/3 1/5 1/3 1/2 5/7 4/5".split())), 5):
        example((Q(-1), *mid, Q(1)))
    print("double-root control and 56 sets with q17 zero verified")


def tables():
    primary = {}
    for line in Path('counts.log').read_text().splitlines()[1:]:
        j, z, allow, n, *w = map(int, line.split())
        assert len(w) == 21
        primary[j,z,allow] = n
    second = {}
    for line in Path('second.log').read_text().splitlines()[1:]:
        j, z, n, m = map(int, line.split())
        second[j,z,1], second[j,z,0] = n,m
    assert primary == second and len(primary) == 14
    print("both enumerations agree in 14 cases")


def selection():
    from select7 import evaluate
    cases = (
        ("-2 -3/2 -4/3 -1 1/4 1/3 1/2", "1246", "6714"),
        ("-3/2 -1 -1/4 1/4 1/3 1/2 2/3", "1256", "6714"),
        ("-19/8 -9/4 -2 -9/10 1/5 95/256 2/5", "1246", "6713"),
        ("-3 -2 -5/4 -13/24 1/6 309/961 1/3", "1256", "6713"),
    )
    for values, low, high in cases:
        u, out, failed = evaluate(values.split())
        assert tuple(out) == (*FIXED, low, high)
        assert failed
        example(tuple(u))
        for code in out:
            x, y, d, e = (u[int(i)-1] for i in code)
            S = tuple(z for z in u if z not in (d,e))
            assert (x,y,d,e) in set(marks(u, S, state(S)))
    for values in ("1 2 3 4 5 6 6", "0 1 2 3 4 5 6", "-1 2 3 4 5 6 7"):
        try:
            evaluate(values.split())
        except ValueError:
            continue
        raise AssertionError(values)
    u, _, _ = evaluate(["-7", "-6", "-5", "-4", "-3", "-2", "-1"])
    assert u == list(range(1,8))
    print("all four selection branches exercised; reflection and invalid inputs checked")


if __name__ == '__main__':
    assert __debug__, "use Python without -O"
    graph()
    identities()
    controls()
    tables()
    selection()
