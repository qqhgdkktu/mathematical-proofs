"""Optional check via SageMath's elliptic curve group and division points."""

from itertools import combinations
from math import prod

from sage.all import EllipticCurve, PolynomialRing, QQ

from six_pairs import CASES


def check(raw):
    a, *inside, b = sorted(map(QQ, raw.split()))
    c = min(inside, key=abs)
    inside.remove(c)
    T = [a, b, c]
    k = a*b*c
    t = a*b+a*c+b*c
    s = sum(T)
    E = EllipticCurve(QQ, [0, t, 0, k*s, k**2])
    points = {}
    for z in inside:
        y = abs(k)*prod((1+h*z).sqrt() for h in T)
        points[z] = E(k*z, y)
    ring = PolynomialRing(QQ, 'w')
    w = ring.gen()
    halves = {}
    for x, y in combinations(inside, 2):
        P = points[x]-points[y]
        assert P[0] > 1
        four = P.division_points(2)
        assert len(four) == 4
        N = max(four, key=lambda A: A[0])
        halves[x, y] = N
        M = points[x]-N
        n = N[0]
        m = M[0]
        assert x < m/k < y and m < n and M-N == points[y]
        U = (w-n)**2
        V = 2*(w*n*(w+n+2*t)+k*s*(w+n)+2*k**2)
        W = (w*n-k*s)**2-4*k**2*(w+n+t)
        forms = [k**2*U+W]
        forms.extend(k**2*U+k*h*V+h**2*W for h in inside if h not in [x, y])
        assert all(g.degree() == 2 and g.discriminant() < 0 for g in forms)
        assert prod(forms).is_squarefree()
        assert forms[0](m).is_square() == (1+x*y).is_square()
    for x, y, z in combinations(inside, 3):
        assert halves[x, y]+halves[y, z] == halves[x, z]
    edge = max(zip(inside, inside[1:]), key=lambda xy: halves[xy][0])
    N = halves[edge]
    coords = [(j*N)[0] for j in range(1, 2*len(inside)-1)]
    assert coords[-1] > 1 and all(x>y for x,y in zip(coords, coords[1:]))
    return edge, len(coords)


if __name__ == '__main__':
    for name, raw, _ in CASES:
        edge, length = check(raw)
        print(name, *edge, 'length', length)
