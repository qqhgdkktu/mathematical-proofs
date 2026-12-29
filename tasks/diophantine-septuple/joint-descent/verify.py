"""Rebuild the enumeration and prove the exclusion. No ellrank or analytic hypothesis."""

from functools import cache
from math import isqrt
from support import coefficients, enumerate_lists, canonical, mul, norm, sf, xor
from covers import screen, roots


@cache
def parameter(h):
    d = sf(norm(h))
    return isqrt(norm(h) // d)


@cache
def reductions(h, p):
    # Z_i/k_i has unit norm d_i at an inert prime.
    a, b = h
    k = parameter(h)
    if k % p == 0:
        assert not (a % p or b % p)
        a //= p
        b //= p
        k //= p
    g = pow(k, -1, p)
    R = roots(p)
    return {
        ((a * u - b * v) * g % p, (a * v + b * u) * g % p)
        for c in range(p)
        for z in R[(1 - c * c) % p]
        for u, v in [mul((c, z), (c, z))]
    }


def mixed(H, p):
    def fits(x, y, dot):
        K = xor(parameter(x), parameter(y))
        return dot % p == 0 if K % p == 0 else bool(roots(p)[dot * K % p])

    def visit(options):
        if not options:
            return True
        j = min(options, key=lambda i: len(options[i]))
        for a, b in options[j]:
            L = {
                i: [(u, v) for u, v in options[i] if fits(H[i], H[j], a * u + b * v)]
                for i in options
                if i != j
            }
            if all(L.values()) and visit(L):
                return True
        return False

    return visit(
        {
            i: [(a, b) for a, b in reductions(h, p) if fits(h, (1, 0), a)]
            for i, h in enumerate(H)
        }
    )


def finish(remaining, other):
    assert all(len(t) < 7 for t in remaining)
    assert remaining == {canonical(t) for t in other if canonical(t) in remaining}
    L = [h for t, v in other.items() if canonical(t) in remaining for h in v]
    print("mixed rows", len(L))
    for p in (3, 7):
        L = [h for h in L if mixed(h, p)]
        print("mixed prime", p, "remaining", len(L))
    assert not L
    print("EXCLUDED every septuple supported on primes <= 37")


def main():
    tc = coefficients()
    print(
        "Tunnell screened, nonzero",
        sum(v is not None for v in tc.values()),
        sum(bool(v) for v in tc.values()),
        flush=True,
    )
    W, other = enumerate_lists(tc)
    assert len(W) == 11025
    finish(screen(W), other)


if __name__ == "__main__":
    main()
