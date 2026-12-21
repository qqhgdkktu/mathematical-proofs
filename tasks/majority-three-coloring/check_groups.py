"""Exact block activation check at degree 73. Python 3.9+, no dependencies.

Compare a probability recurrence over active subsets to a direct convolution.
Count the full-row and the trial charges separately.
"""

from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from math import comb

Z = Q(45, 44)
# Minimum number of blocks hit twice given 0 through 9 blocks hit three times.
CUTS = (26, 23, 20, 18, 15, 13, 10, 8, 5, 2)


@lru_cache(None)
def prob(a, b, j):
    if j < 0 or j > a+b:
        return Q(0)
    if a:
        return (2*prob(a-1, b, j) + prob(a-1, b, j-1))/3
    if b:
        return (prob(0, b-1, j) + 2*prob(0, b-1, j-1))/3
    return Q(1)


@lru_cache(None)
def direct(a, b, j):
    return Q(sum(
        comb(a, i)*comb(b, j-i)*2**(a-i+j-i)
        for i in range(max(0, j-b), min(j, a)+1)
    ), 3**(a+b))


def gap_graph():
    # Difference multiplicities give both common predecessors and successors.
    modulus = 2*3**68+2
    steps = set(range(1,8)) | {3**j for j in range(3,69)}
    counts = Counter((u-v)%modulus for u in steps for v in steps if u != v)
    assert len(steps) == 73 and all(0 < x < modulus for x in steps)
    assert max(counts.values()) == counts[1] == 6
    assert modulus%2 == 0 and sum(x%2 == 0 for x in steps) == 3
    assert min(3*k+t for k,t in enumerate(CUTS)) == 26


def check():
    gap_graph()
    centers, trials = [], []
    profiles = 0
    comparisons = 0
    for k in range(25):
        for b in range((73-3*k)//2 + 1):
            a = 73-3*k-2*b
            allowed = k >= 10 or b >= CUTS[k]
            # At most 47 occupied blocks, or 49 neighbors in 24 blocks.
            packed = 3*k + 2*min(b,24-k) + min(a,max(0,24-k-b))
            if a+b+k <= 47 or packed >= 49:
                assert allowed
            if not allowed:
                continue
            profiles += 1
            r = 37-k
            full = sum((prob(a,b,j) for j in range(r,a+b+1)), Q(0))
            assert full == sum(direct(a,b,j) for j in range(r,a+b+1))
            pivotal = Q(0)
            for i in range(a+1):
                for j in range(b+1):
                    if i+j == a+b:
                        continue
                    v = prob(i,j,r-1)
                    assert v == direct(i,j,r-1)
                    comparisons += 1
                    pivotal = max(pivotal,v)
            scale = Z**(a+b+1)/(Z-1)
            centers.append((3*full*scale,k,b))
            trials.append((73*pivotal*scale,k,b))
    c, t = max(centers), max(trials)
    assert c[0] < Q(29367,10**6)
    assert t[0] < Q(966057,10**6)
    assert c[0] + t[0] < Q(995424,10**6)
    assert c[1:] == t[1:] == (9,2)
    assert all(choices / Z > Q(9,5)**size for size, choices in [(1,3),(2,6),(3,6)])
    print(profiles,"allowed profiles,",comparisons,"pivotal comparisons")
    print("Center < 0.029367, trials < 0.966057, total < 0.995424.")
    print("Both maxima occur at nine full triples and two double hits.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check()
