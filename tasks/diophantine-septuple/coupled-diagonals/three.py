"""Quadratic reciprocity certificate for the three-square obstruction."""
from fractions import Fraction as Q
from math import isqrt, prod


def mod(x, m):
    return x.numerator * pow(x.denominator, -1, m) % m


def vp(x, p):
    def order(n):
        assert n
        k = 0
        while n % p == 0:
            n //= p
            k += 1
        return k
    return order(x.numerator) - order(x.denominator)


def character_table(N, D, omega, R, S, p):
    m = 16 if p == 2 else p
    n, d, o, r, s = (mod(x, m) for x in (N, D, omega, R, S))

    def choose(x, y):
        # Either sign has the same local character. Use a unit at odd
        # primes, and order 0 or 1 at 2, to compute it from the residues.
        k = 4 if p == 2 else p
        for sign in (1, -1):
            t = (x + sign*y) % m
            if t % k:
                if p != 2:
                    return 1 if pow(t, (p-1)//2, p) == 1 else -1
                e = int(t % 2 == 0)
                return (-1)**(((t >> e) - 1)//2 + e)
        raise AssertionError("No accessible sign")

    signs, count = set(), 0
    for t in ([1] if p == 2 else [1, 0]):
        for g in (range(m) if t else [1]):
            for h in range(m):
                if (g*g + h*h - o*t*t) % m:
                    continue
                for w in range(m):
                    if (w*w + n*g*g - d*d*t*t) % m:
                        continue
                    count += 1
                    signs.add(choose(o*t, r*g + s*h) * choose(d*t, w))
    assert len(signs) == 1
    return count, signs.pop()


def main():
    if not __debug__:
        raise RuntimeError("Run without -O")
    T1, T2, T3 = (Q(-141795157, 66336720), Q(-18262840455, 8542647152),
                  Q(23616519680, 52002574233))
    A, m = T2*T3, T1*T2*T3
    k = 1 + A
    N, K, L = 1 + m*m, 4*k*(m*m - A), -4*A*k
    D = Q(731504059805211, 139373773314889)
    R = Q(-158269951490, 115471228927)
    S = Q(-210240036223, 115471228927)
    omega = N - L
    assert D*D == N*N-K and R*R+S*S == omega
    assert vp(omega, 173) == 1 and vp(D*D-N*R*R, 163) == 1
    assert N != K/N and K/N != L and N != L
    for z, i in [(N-(2*D/(N+1))**2, 2), (Q(1), 1), (K, 0)]:
        for j, x in enumerate((N-z, N*z-K, z-L)):
            if i != j:
                a = x.numerator*x.denominator
                assert a > 0 and isqrt(a)**2 == a

    b = 5*13*19
    assert b == 1235 and b % 8 == 3
    # Cover all primes dividing N, D, omega or denominators of R, S.
    support = [3, 7, 11, 17, 23, 71, 173, 307, 373, 1129, 1669,
               9781, 11437, 235181, 687457]
    assert all(all(p % i for i in range(2, isqrt(p)+1)) for p in support)
    for x in (N, D, omega, R.denominator, S.denominator):
        t = abs(x.numerator*x.denominator)
        assert t
        for p in support:
            while t % p == 0:
                t //= p
        assert t == 1
    nonsplit = {}
    for p in support:
        if pow(b, (p-1)//2, p) == 1:
            continue
        nonsplit[p] = tuple(vp(x, p) for x in (N, R, S, omega, D))
    assert nonsplit == {
        3: (0, 0, 0, 0, 1),
        7: (0, 3, 1, 2, 2),
        17: (-2, -1, -1, -2, -2),
        71: (-2, -1, -1, -2, -2),
        1669: (2, 1, 1, 2, 2),
    }
    assert mod(omega, 3) == 2 and mod(N, 7) == 1
    assert mod(N, 8) == 5
    assert all(mod(N, p) == 1 for p in (5, 13, 19))
    print("Exceptional valuation rows:", nonsplit)
    table = {p: character_table(N, D, omega, R, S, p)
             for p in (2, 5, 13, 19)}
    assert table == {2: (64, 1), 5: (10, 1), 13: (26, -1), 19: (38, 1)}
    assert prod(sign for count, sign in table.values()) == -1
    print("Residue counts and local signs:", table)


if __name__ == "__main__":
    main()
