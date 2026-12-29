"""An all-place soluble triangle with three soluble edges but no rational triangle.
The spectral estimate for large primes and the isogeny argument are in the paper.
This checker uses only integer arithmetic. Run with assertions enabled.
"""
from math import gcd, isqrt, prod

if not __debug__:
    raise RuntimeError("Enable assertions")


def prime(p):
    return p > 1 and all(p % j for j in range(2, isqrt(p) + 1))


def qr(x, p):
    return pow(x, (p - 1) // 2, p) == 1


def rotate(H, u, v):
    # Numerator of H ((u+iv)/(u-iv))^2 over (u^2+v^2)^2.
    a, b = H
    c = u**4 - 6*u*u*v*v + v**4
    s = 4*u*v*(u*u - v*v)
    return a*c - b*s, a*s + b*c


def dot(A, B):
    return A[0]*B[0] + A[1]*B[1]


def choices(H, p):
    for v in range(p):
        if (1 + v*v) % p:
            a, b = rotate(H, 1, v)
            if qr(a, p):
                yield a % p, b % p


def local(H, J, p):
    # Nonzero square residues persist on open neighbourhoods.
    B = list(choices(J, p))
    return next((a, b) for a in choices(H, p) for b in B if qr(dot(a, b), p))


def upper(b, primes):
    # Necessary conditions for d U^4+(b/d) V^4 to be a square, gcd(U,V)=1.
    divs = [1] if b > 0 else [1, -1]
    for q in (2, *primes):
        if b % q == 0:
            divs += [q*d for d in divs]
    squares = {j*j % 256 for j in range(256)}
    keep = []
    for d in divs:
        e = b // d
        if not any((d + e*j**4) % 256 in squares or
                   (e + d*j**4) % 256 in squares for j in range(256)):
            continue
        if all(qr(d, p) or qr(e, p) for p in primes):
            keep.append(d)
    return sorted(keep)


def check():
    H, J = (4, 21), (49, 33)
    K = dot(H, J), H[1]*J[0] - H[0]*J[1]
    assert K == (889, 897)
    assert H[0] == 2**2 and J[0] == 7**2 and K[0] % 8 == 1
    assert rotate(K, 3, -2) == (43**2, -213423)
    small = [p for p in range(3, 321) if prime(p)] + [349, 457]
    for p in small:
        a, b = local(H, J, p)
        assert all(qr(x, p) for x in (a[0], b[0], dot(a, b)))
    print("odd local witnesses", len(small), "including", small[-2:])
    C = []
    for L, M, odd, r, w, f in [
            (H, 457, (457,), 2, 21, 1),
            (J, 3490, (5, 349), 7, 33, 1),
            (K, 1594930, (5, 349, 457), 43, -213423, 13)]:
        assert M == prod(odd) * (1 if M % 2 else 2) == dot(L, L)
        assert all(prime(q) for q in odd) and len(set(odd)) == len(odd)
        assert r**4 + w*w == M*f**4 and gcd(f, 7) == 1
        A, B = upper(-M, odd), upper(4*M, odd)
        assert A == [-M, -1, 1, M] and B == [1, M]
        points = [(x,y) for x in range(7) for y in range(7)
                  if (y*y - x**3 + M*x) % 7 == 0]
        assert len(points) == 7 and sum(y == 0 for x,y in points) == 3
        C.append((r*pow(f, -1, 7))**2 % 7)
        print(M, A, B, "real part mod 7", C[-1])
    assert C == [4, 0, 1]
    assert (457 - C[0]**2) % 7 == 0 and C[0]*C[1] % 7 != C[2]
    print("rational compatibility excluded at 7")


if __name__ == "__main__":
    check()
