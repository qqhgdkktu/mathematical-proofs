"""Check reduced denominators q in x=(t/q)^2, independently of PARI/GP."""
from bisect import bisect_right
from math import gcd, isqrt


def admissible(a, bound):
    # An odd prime dividing q must split in Q(sqrt(a)), since it cannot divide t.
    prime = bytearray([1]) * (bound + 1)
    for j in range(2, isqrt(bound)+1):
        if prime[j]:
            prime[j*j::j] = bytes(bound//j - j + 1)
    ok = bytearray([1]) * (bound + 1)
    for p in range(3, bound + 1, 2):
        # The test must only be applied at primes.
        if prime[p] and pow(a, (p - 1) // 2, p) != 1:
            ok[p::p] = bytes(bound // p)
    return [q for q in range(1, bound + 1) if ok[q]]


def divisor_pairs(value):
    total = value
    factors = []
    p = 2
    while p * p <= value:
        powers = [1]
        while value % p == 0:
            value //= p
            powers.append(powers[-1] * p)
        if len(powers) > 1:
            factors.append(powers)
        p += 1
    if value > 1:
        factors.append([1, value])
    divisors = [1]
    for powers in factors:
        divisors = [d * f for d in divisors for f in powers]
    assert max(divisors) == total
    return [(d, total // d) for d in divisors if d * d <= total]


def test(n, h, a, bound):
    assert n * h % a == 0
    allowed = admissible(a, bound)
    pairs = [(r*r, s*s, ((n-h)*r*s)**2)
             for r in allowed
             for s in allowed[:bisect_right(allowed, bound // r)]
             if gcd(r, s) == 1]
    splits = divisor_pairs(n*h//a)
    hits = []
    for d, e in splits:
        assert a*d*e == n*h
        for R, S, c in pairs:
            m = d*R - e*S
            w = a*m*m - c
            if w <= 0:
                continue
            t = isqrt(w)
            if t*t == w and gcd(t, R*S) == 1:
                assert t*t + (n+h)**2*R*S == a*(d*R+e*S)**2
                hits.append((d, e, isqrt(R), isqrt(S), t))
    return len(splits), len(pairs), hits


if __name__ == "__main__":
    B = 50_000
    assert (3, 7, 5, 1, 364) in test(29, 21, 29, 5)[2]
    print("positive control at q=5 OK", flush=True)
    n, h = 20650103287241, 2799790787241
    for a, count in [(1361, 448), (61081, 224), (83131241, 112)]:
        rows, pairs, hits = test(n, h, a, B)
        assert rows == count
        print(a, "forms", rows, "pairs per form", pairs, "hits", hits, flush=True)
        assert not hits
