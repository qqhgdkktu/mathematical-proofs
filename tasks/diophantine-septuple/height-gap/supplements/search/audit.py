"""Standard-library direct check of all 17 irregular targets and 44 near misses."""
import sys,csv,itertools,math
from fractions import Fraction as Q
from collections import defaultdict
C=itertools.combinations
def canon(t):
    t=tuple(sorted(t))
    return min(t,tuple(-v for v in t[::-1]))
def regular(t):
    e=lambda j:sum(math.prod(a) for a in C(t,j))
    return (e(1)-e(5))**2==4*(1+e(2)+e(4))
def sq(q):
    n=q.numerator*q.denominator
    return n>=0 and math.isqrt(n)**2==n
F={tuple(map(Q,r.split()[1:])) for r in open("compare.log") if r.startswith("TARGET ")}
assert len(F)==17
for t in F:
    assert t==canon(t) and len(set(t))==len(t)==5 and all(t)
    assert all(sq(1+a*b) for a,b in C(t,2))
    assert all(not regular(u) for n in (3,4,5) for u in C(t,n))
H=defaultdict(set)
for row in csv.DictReader(open(sys.argv[1])):
    t=tuple(map(Q,row["entries"].split()))
    for i,x in enumerate(t):
        f=t[:i]+t[i+1:]
        b=canon(f)
        H[b].add(x if b==f else -x)
assert set(H).isdisjoint(F)
expected={canon(f+(a,b)) for f,v in H.items() for a,b in C(v,2)}
assert len(expected)==44 and all(sum(sq(1+a*b) for a,b in C(t,2))==20 for t in expected)
for path in ("graph.log","deeper.log"):
    assert expected=={tuple(map(Q,r.split()[1:])) for r in open(path) if r.startswith("near ")}
print("verified via Fraction and isqrt: 17 irregular quintuples, 170 square tests, 272 nonzero regularity tests, 44 previously present 20/21 tuples")
