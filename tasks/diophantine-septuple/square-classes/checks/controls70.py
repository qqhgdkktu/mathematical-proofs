"""Count rational points forced on the degree-eight covers. Check limits of this test."""
from fractions import Fraction as Q
from math import isqrt,prod
from itertools import combinations as choose
from collections import Counter
import csv,lzma
def sq(x):
    return x>=0 and isqrt(x.numerator*x.denominator)**2==x.numerator*x.denominator
def good(x,y):return sq(1+x*y)
def check(S):
    assert len(S)==len(set(S)) and 0 not in S
    return sum(good(x,y) for x,y in choose(S,2))
def lower(S,A):
    total=8
    for t in S:
        if t in A or not all(good(t,x)for x in A):continue
        total+=4 if any(1+x*t==0 for x in A) else 8
    return total
def counts(S):
    C=Counter(lower(S,A)for j in (3,4)for A in choose(S,j))
    return sum(v for n,v in C.items() if n>16)
def height(x):return max(abs(x.numerator),x.denominator)
def poly(a):
    s=[Q(1)]
    for v in a:s=[x+y*v for x,y in zip(s+[Q(0)],[Q(0)]+s)]
    return s
def eta(a):
    return max(height(t)for t in poly(a))
def plane(A,t):
    # degrees 4 and 5, exceptional t handled separately
    best=None
    for j in (1,2):
        for d in choose(A,j):
            e=tuple(x for x in A if x not in d)
            Z=max(eta(e),eta(d))
            if best is None or Z<best:best=Z
            assert len(e)<=4 and len(d)+2<=4
            if t:
                F=lambda s:prod(1+v*t for v in s)
                if F(d):
                    assert sq(F(e)/F(d))
                    assert all(sum(x*t**i for i,x in enumerate(poly(z)))==F(z)for z in [e,d])
                else: assert any(t==-1/v and height(t)==height(v)for v in d)
    return best
if __name__=='__main__':
    for r in ['1/16 33/16 17/4 105/16','1 3 8 120 777480/8288641']:
        S=tuple(map(Q,r.split()))
        assert check(S)==len(S)*(len(S)-1)//2
    assert lower((Q(1),Q(3),Q(8),Q(-1,8)),(Q(1),Q(3),Q(8)))==8
    # True zero on one leg and two square legs, including a branch at the last entry.
    A=(Q(-1),Q(3),Q(8),Q(15))
    assert lower(A+(Q(1),),A)==12
    assert lower(A+(Q(1),),A[:3])>=12
    A=(Q(3),Q(8),Q(15),Q(-1))
    assert lower(A+(Q(1),),A)==12
    assert plane(A+(Q(24),),Q(1))>=1
    with lzma.open('graph/sextuples.csv.xz','rt') as f:
        rows=[tuple(map(Q,r['entries'].split()))for r in csv.DictReader(f)]
    assert len(rows)==4388
    assert check(rows[0])==15
    a=rows[0][:5]
    print('example',*a,'sixth',rows[0][-1])
    print('height of coefficients, quintic',eta(a),'quartic',plane(a,rows[0][-1]))
    C=Counter()
    for line in open('graph/samples.tsv'):
        tag,*row=line.split()
        row=tuple(map(Q,row))
        assert check(row)==20
        C[counts(row)]+=1
    print('20/21 samples, elliptic factors certified using only known fibers',sorted(C.items()))
    print('AS-001 passes all',counts(tuple(map(Q,open('graph/samples.tsv').readline().split()[1:]))))
    print('all possible lower counts for hypothetical septuple with 0 to 3 zeros')
    for j in [3,4]:
        print(j,[8+8*(7-j)-4*z for z in range(4)])
    assert sum(C.values())==127
