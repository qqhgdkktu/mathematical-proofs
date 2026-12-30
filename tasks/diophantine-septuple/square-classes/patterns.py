"""Independent exact controls for the signs in the note. Run with Python 3."""
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt, prod
from collections import Counter

assert __debug__
def square(z):
    n=z.numerator*z.denominator
    return n>=0 and isqrt(n)**2==n
def prime(p):
    return p>=2 and all(p%q for q in range(2,isqrt(p)+1))
def red(x,p):
    return (x.numerator * pow(x.denominator,-1,p))%p

S=tuple(map(Q,'221/1260 175/324 203/180 81/35 265/28 1120/9'.split()))
assert all(square(1+x*y) for x,y in combinations(S,2))
t=Q(707,20)
T=tuple(1+x*t for x in S)
assert all(z>0 for z in T) and t not in S
assert (T[0],T[3],T[5])==tuple(z*z for z in (Q(161,60),Q(91,10),Q(199,3)))
V=(T[1],T[2],T[4])
assert V==tuple(map(Q,'26041/1296 147121/3600 5369/16'.split()))
assert all(not square(prod(U)) for n in (1,2,3) for U in combinations(V,n))
print('t',t,'three exact roots and seven nonsquare products verified')
assert (10905-671)**2-98**2*10905==3136
assert 2*(10905-671)>98**2
assert (10049-223)**2>98**2*10049
seen={}
for p in range(10905,11500):
    if not prime(p):continue
    nums=tuple(red(a,p) for a in S)
    b=red(t,p)
    if len(set(nums+(b,0)))!=8:continue
    squares={i*i%p for i in range(1,p)}
    def signs(j):
        res=tuple((1+x*j)%p for x in nums)
        if 0 in res:return None
        return ''.join('+' if r in squares else '-' for r in res)
    s=signs(b)
    if s:
        assert all(s[j]=='+' for j in (0,3,5))
        seen.setdefault(s,p)
    if p not in (10909,11003,11027,11131):continue
    if p in (11003,11027):assert s=='++++++'
    if p==11131:assert s=='+--+-+'
    counts=Counter(filter(None,(signs(i) for i in range(1,p) if i not in nums)))
    assert len(counts)==64
    assert min(counts.values())*64+671>=p or (p-671-64*min(counts.values()))**2<=98**2*p
    print(p,'masks',len(counts),'minimum',min(counts.values()),'maximum',max(counts.values()),'at t',s)
assert len(seen)==8
print('all eight remaining sign patterns at t',sorted(seen.items()))
