"""Cross-check two full ledgers, a known sixth element per row and boundary cases."""
import csv
from collections import Counter
from fractions import Fraction as F
from math import gcd,isqrt,lcm
from pathlib import Path
import census as c

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
root=Path(__file__).resolve().parent

def ledger():
    with (root/'verified.csv').open() as f:
        py=list(csv.DictReader(f))
    with (root/'crosscheck-rational.csv').open() as f:
        cpp=list(csv.reader(f))
    with (root/'sample.csv').open() as f:
        sample=list(csv.DictReader(f))
    assert len(sample)==len(py)==len(cpp)==len({r['id'] for r in sample})==443
    for r,a,b in zip(sample,py,cpp):
        assert r['id']==a['id'] and a['in_72']==r['in_72']
        assert [a['id'],a['q'],a['g'],a['equations']]==b[:4]
        assert a['repeats']==' '.join(str(F(int(x)*int(b[2]),int(b[1]))) for x in b[5].split())
        assert not a['extensions']
    print('Rows, equations, Python survivors, GMP survivors, repetitions')
    print(len(py),sum(int(r['equations']) for r in py),sum(int(r['after_sieve']) for r in py),
          sum(int(r[4]) for r in cpp),sum(bool(r['repeats']) for r in py))
    assert {int(r['g']) for r in py}=={1,2}
    assert sum(int(r['in_72']) for r in py)==72
    return sample

def remove_one(t):
    for i,x in enumerate(t):
        w=t[:i]+t[i+1:]
        q=lcm(*(a.denominator for a in w))
        g=gcd(*(int(q*a) for a in w))
        b=tuple(int(a*q)//g for a in w)
        z=x*g/q
        yield abs(z.numerator),i,b,z

def profile_count(b,z):
    n=abs(z.numerator)
    Q=isqrt(z.denominator)
    assert Q*Q==z.denominator
    columns=[]
    for p in range(2,n+1):
        if n%p:
            continue
        m=1
        while n%p==0:
            n//=p
            m*=p
        if p==2:
            assert m%8==0
            m//=2
        col=[]
        for a in (0,)+b:
            r=a*z.numerator+Q*Q
            y=isqrt(r)
            assert y*y==r
            assert (y-Q)%m==0 or (y+Q)%m==0
            col.append(1 if (y-Q)%m==0 else -1)
        columns.append(col)
    return len(columns)

def main():
    sample=ledger()
    c.LIMIT=22000000
    c.PRIMES=c.sieve(c.LIMIT)
    histogram=Counter()
    for r in sample:
        t=tuple(map(F,r['entries'].split()))
        c.normalize(t)
        n,i,b,z=min(remove_one(t))
        assert n<256
        count=profile_count(b,z)
        assert count<=4
        histogram[count]+=1
        assert z in c.solve(b)[-1],r['id']
    print('Known sixth elements recovered by number of distinct numerator primes',dict(sorted(histogram.items())))
    for n,Q in [(1,5),(-1,4),(8,7),(-8,9),(45,32),(8*3*5*7*11,79),(-3*5*7*11*13,526)]:
        roots=[i for i in range(2*abs(n)+100) if i!=Q and (i*i-Q*Q)%abs(n)==0]
        b=tuple((x*x-Q*Q)//n for x in roots[:6])
        assert len(b)==6 and gcd(*b)==1
        z=F(n,Q*Q)
        assert profile_count(b,z)<=5
        assert z in c.solve(b)[-1]
        print('Planted star',n,Q,'zero root',0 in roots[:6])
    print('All checks passed.')

if __name__=='__main__':
    main()
