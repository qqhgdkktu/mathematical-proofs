"""Enumerate square-class patterns and verify a six-nonsquare example."""
from fractions import Fraction as Q
from itertools import combinations as choose
from math import comb, isqrt, prod
from collections import Counter


def square(z):
    n = z.numerator*z.denominator
    return n >= 0 and isqrt(n)**2 == n


def patterns(seq=(0,)):
    # The first label is the constant class of 1.
    if len(seq)==7:
        yield seq
    else:
        for i in range(2+max(seq)):
            yield from patterns(seq+(i,))


def score(labels, zero):
    # The six positions have indices 0,...,5. A seventh position holds z.
    def code(i,j):
        if 6 in (i,j):
            return labels[min(i,j)]
        return None if {i,j}==zero else 0

    def link(i,j,k):
        a,b = code(i,k),code(j,k)
        return a is None or b is None or a==b

    return sum(code(x,y) in (None,0) and link(x,y,d) and link(x,y,e)
               for x,y in choose(range(7),2)
               for d,e in choose([i for i in range(7) if i not in (x,y)],2))


def verify_bound():
    patterns_seen=0
    best=Counter()
    for seq in patterns():
        patterns_seen+=1
        counts=Counter(seq)
        b=sum(n for n in counts.values() if n>1)
        labels=seq[1:]
        s=labels.count(0)
        pairs=sum(comb(c,2) for c in Counter(labels).values())
        for zero in (set(),{0,5}):
            known=score(labels,zero)
            extras=sum(comb(s-1+int(i in zero and labels[5-i]!=0),2)
                       for i in range(6) if labels[i]==0)
            assert known==90+4*pairs+extras
            if known>114:
                assert b>=5
                parts=sorted(Counter(labels).values())
                assert max(counts.values())>=5 or parts in ([2,4],[3,3])
            if b>4:
                continue
            assert (known==114)==(s==0 and 4 in counts.values())
            best[bool(zero)]=max(best[bool(zero)],known)
    assert patterns_seen==877 and best=={False:114,True:114}
    print('All 877 partitions checked, both fixed-zero cases. Every score above 114 covered by the list of 46 curves.')
    print('877 partitions, maximum for support at most four:',dict(best))


def direct(B,z):
    def passes(x,y,d,e):
        return all(square(t) for t in (1+x*y,(1+x*d)*(1+y*d),(1+x*e)*(1+y*e)))
    return sum(passes(x,y,d,e)
               for x,y in choose((*B,z),2)
               for d,e in choose([a for a in (*B,z) if a not in (x,y)],2))


def example():
    B=tuple(map(Q,'-455/288 -243/160 -56/45 136/405 77/160 50/81'.split()))
    z=Q(11305,17882)
    assert all(square(1+r*s) for r,s in choose(B,2))
    factors=[1+r*z for r in B]
    assert all(q>0 and not square(q) for q in factors)
    assert all(square(q*8941) for q in factors[:4])
    assert [ij for ij in choose(range(6),2) if square(prod(factors[i] for i in ij))]==list(choose(range(4),2))
    assert direct(B,z)==114
    print('S3573',z,'passes',direct(B,z),'groups, all six new edges fail')
    print('factors',*[str(q) for q in factors])
    print('first four factors times 8941',*[str(q*8941) for q in factors[:4]])


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    verify_bound()
    example()
