"""Polynomial verification of (9) in the note, with L cleared using duplication."""
from itertools import product


def disc(p):
    a, b, c = p
    return b*b - 4*a*c


def det(u, v, w):
    a, b, c = u
    d, e, f = v
    g, h, i = w
    return a*(e*i-f*h) - b*(d*i-f*g) + c*(d*h-e*g)


def evaluate(p, x):
    return p[0]*x*x + p[1]*x + p[2]


def verify(a, b, c, n):
    s, t, k = a+b+c, a*b+a*c+b*c, a*b*c
    U = (1, -2*n, n*n)
    V = (2*n, 2*(n*n+2*n*t+k*s), 2*k*s*n+4*k*k)
    W = (n*n, -2*n*k*s-4*k*k, k*k*(s*s-4*(n+t)))
    f = lambda x: (x+a*b)*(x+a*c)*(x+b*c)
    fn = f(n)
    H = evaluate(W, n)
    assert det(U, V, W)**2 == 4*(H+4*a*b*fn)*(H+4*a*c*fn)*(H+4*b*c*fn)
    F = tuple(k*k*u+w for u, w in zip(U, W))
    assert disc(F) == 4*k*k*(4*fn-H)
    for z in range(-2, 3):
        G = tuple(k*k*u+k*z*v+z*z*w for u, v, w in zip(U, V, W))
        assert disc(G) == 16*k*k*fn*z*(z-a)*(z-b)*(z-c)
        assert evaluate(V,z)**2 - 4*evaluate(U,z)*evaluate(W,z) == 16*f(z)*fn


if __name__ == '__main__':
    assert __debug__
    # The U, V, W rows have individual degree <= 0, 2, 4 in each
    # triple entry, respectively, and <= 2 in n. Squaring the determinant
    # gives degree <= 12 separately. H + 4ab f(n) has degree <= 4.
    # All other differences have degree <= 12 in a,b,c,n and <= 4 in z.
    for sample in product(range(-6, 7), repeat=4):
        verify(*sample)
    print("verified discriminants, determinant and chord identity on 13^4 points")
    print("five test values of each additional variable, exact integer arithmetic")
