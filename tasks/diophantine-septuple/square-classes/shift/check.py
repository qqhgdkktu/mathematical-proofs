from fractions import Fraction as Q
from math import gcd,isqrt,prod
from collections import Counter
import sys
def square(t):
    n=t.numerator*t.denominator
    return n>=0 and isqrt(n)**2==n
stats=Counter()
records=Counter()
def check(X,Y,D,U):
    Z=X+Y
    assert 0<X<Y and gcd(X,Y,D)==1
    xyz=[X,Y,-Z]
    abc=[Q(D*D,i*i)-1 for i in xyz]
    q=Q(U,X*Y*Z)
    assert q>0 and q*q==prod(abc)
    anchors=[q/h for h in abc]
    assert len(set(anchors))==3
    assert prod(anchors)==q
    assert all(1+abc[i]==Q(D,xyz[i])**2 for i in range(3))
    assert sum(Q(i,D) for i in xyz)==0
    stats['triples']+=1
    stats['positive' if D>Z else 'mixed']+=1
    for i in range(4):
        if i==3:
            x=Q(1)
        else:
            A,B,C=abc[i:]+abc[:i]
            x=-A+(B-A)*(C-A)/(1+A)
            assert x==1+Q(2*D*D,xyz[(i+1)%3]*xyz[(i+2)%3])
        if not x:
            stats['poles',i]+=1
            continue
        y=-q/x
        assert square(1+y*y)
        if y in anchors:stats['repeats',i]+=1
        vals=[1+h*y for h in anchors]
        if 0 in vals: stats['zero',i]+=1
        bits=tuple(square(v) for v in vals)
        records[i,sum(bits)]+=1
        if sum(bits)>=2:
            print('case',X,Y,Z,D,i,bits,*anchors,y,*vals)
        if sum(bits)==3:stats['qualifies',i]+=1
for row in sys.stdin:
    check(*map(int,row.split()))
print(stats)
print(sorted(records.items()))
