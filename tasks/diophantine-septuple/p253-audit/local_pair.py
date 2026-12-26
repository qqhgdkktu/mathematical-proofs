"""Finite local contributions for two five-factor Jacobians, measured relative to x=0."""

from fractions import Fraction as Q
from math import prod
from collections import Counter
import two_jacobians as tj
from elliptic import val
from split_rank import factors
import arithmetic as h


def v(t, p):
    return val(t, p) if t else 10**6


def square(t, p):
    if not t:
        return True
    a = v(t, p)
    if a % 2:
        return False
    u = t / Q(p) ** a
    m = 8 if p == 2 else p
    i = u.numerator * pow(u.denominator, -1, m) % m
    return i == 1 if p == 2 else pow(i, (p - 1) // 2, p) == 1


class Curve:
    def __init__(self, sid, index):
        tj.initialize(sid, index)
        self.T = tj.T
        self.U, self.V, self.L, self.R = tj.U, tj.V, tj.L, tj.R
        self.d, self.delta = tj.disc, h.delta
        self.S = tj.S
        self.cache = {}

    def height(self, w, p):
        if v(w, p) < 0:
            return Q(2 * v(w, p))
        if (p, w) not in self.cache:
            h.delta = self.delta
            h.disc = self.d
            self.cache[p, w] = tj.mu(h.theta(w), p)
        return self.cache[p, w]

    def ball(self, c, k, p):
        # x=c+O(p^k). A local comparison point need not be a simultaneous solution.
        w = self.U + self.V * c
        m = k + v(self.V, p)
        if v(w, p) < 0 and v(w, p) < m:
            return Q(2 * v(w, p))
        if m <= 0 or v(w, p) < 0:
            return
        f = prod(w - r for r in self.R)
        e = v(2, p)
        if p != 2 and (v(f, p) == 0 or sum(v(w - r, p) > 0 for r in self.R) == 1):
            return Q(0)
        if f and 2 * m > v(f, p) + 2 * e and square(f, p):
            return self.height(w, p)
        # At a ramification point the other factors have fixed valuations.
        for r in self.R:
            if v(w - r, p) >= m and m > 2 * e + sum(
                v(r - t, p) for t in self.R if t != r
            ):
                return self.height(r, p)


def contributions(A, B, p):
    assert A.T == B.T
    T = A.T
    a0 = A.height(A.U, p)
    b0 = B.height(B.U, p)
    v2 = v(2, p)
    stats = Counter()
    examples = {}

    def rec(c, k):
        assert k < 38, (p, c, k)
        stats[k] += 1
        if sum(stats.values()) > 300000:
            raise ValueError((p, "many balls", stats))
        for t in T:
            r = 1 + t * c
            if v(r, p) + 2 * v2 < k + v(t, p):
                if not square(r, p):
                    return
        a = A.ball(c, k, p)
        b = B.ball(c, k, p)
        if a != None and b != None:
            examples.setdefault(a - b - a0 + b0, (c, k))
            return
        for i in range(p):
            rec(c + i * Q(p) ** k, k + 1)

    low = -max(v(A.V, p), v(B.V, p), 0)
    assert v(A.U, p) >= 0 and v(B.U, p) >= 0
    # For v(x)<low both w's have negative valuation. The difference is constant.
    # The far tail is possible only if every ratio t_i/t_1 is a square.
    tail = min([low] + [-v(t, p) - 2 * v2 for t in T])
    if all(square(t / T[0], p) for t in T):
        examples[2 * v(A.V / B.V, p) - a0 + b0] = ("tail", tail)
    for k in range(tail, 0):
        for i in range(1, p):
            rec(i * Q(p) ** k, k + 1)
    rec(Q(0), 0)
    assert 0 in examples
    return examples, stats


def search(sid, I):
    A, B = (Curve(sid, index) for index in I)
    supp = sorted(set(factors(A.d)) | set(factors(B.d)))
    assert all(
        set(factors(c.V.numerator * c.V.denominator)) <= set(supp)
        and c.U.denominator == 1
        for c in (A, B)
    )
    out = {}
    for p in supp:
        e, s = contributions(A, B, p)
        print(sid, p, sum(s.values()), len(e), [str(a) for a in sorted(e)], flush=True)
        if len(e) > 1:
            out[p] = sorted(e)
    return out


if __name__ == "__main__":
    import sys

    for sid, I in [("S2529", ["12356", "12345"]), ("S1566", ["12346", "12345"])]:
        if len(sys.argv) == 1 or sid in sys.argv:
            search(sid, I)
