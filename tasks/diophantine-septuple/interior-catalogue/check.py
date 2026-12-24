"""Interior markings on putative extensions of a fixed published catalogue."""

from collections import Counter
import csv
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations as choose, product
from math import isqrt, prod
from pathlib import Path
import sys

DIGEST = 'd10995b7a9c7158d4530970ab25bce1da10957dc8c75fff2da132891b2ac6496'


def square(v):
    u = v.numerator*v.denominator
    return u >= 0 and isqrt(u)**2 == u


def root(v):
    assert square(v)
    return Q(isqrt(v.numerator*v.denominator), v.denominator)


def candidates(T, d, x, y):
    a,b,c = T
    k = a*b*c
    s,t = sum(T), a*b+a*c+b*c
    r = (a*b,a*c,b*c)
    f = lambda w: prod(w+h for h in r)
    L = ((root(f(k*x))+root(f(k*y)))/(k*(x-y)))**2-t-k*(x+y)
    assert L>1
    # All four abscissae over the same difference by the halving formula.
    h,i,j = (root(L+w) for w in r)
    halves = {L+u*h*i+v*h*j+u*v*i*j for u,v in product([-1,1],repeat=2)}
    assert len(halves)==4
    for n in halves:
        assert 4*L*f(n)==(n*n-k*s)**2-4*k*k*(2*n+t)
        A = (k+d*n)**2
        B = -2*k*k*n+2*k*d*(n*(n+2*t)+k*s)-2*d*d*k*(n*s+2*k)
        C = k*k*n*n+2*k*d*(k*s*n+2*k*k)+d*d*k*k*(s*s-4*(n+t))
        assert A != 0
        delta = B*B-4*A*C
        assert delta==16*k*k*f(n)*d*prod(d-z for z in T)>0
        for sign in (-1,1):
            w = (-B+sign*root(delta))/(2*A)
            U = (w-n)**2
            V = 2*(w*n*(w+n+2*t)+k*s*(w+n)+2*k*k)
            W = (w*n-k*s)**2-4*k*k*(w+n+t)
            G = lambda z: k*k*U + k*z*V+z*z*W
            assert G(d)==0 and k*k*U+W>0
            assert W!=0 and U!=0
            e = k*k*U/(d*W)
            assert G(e)==0
            yield e


def verify(path):
    assert sha256(path.read_bytes()).hexdigest()==DIGEST
    counts, occurrences, labels = Counter(), Counter(), set()
    with path.open(newline='') as fp:
        for record in csv.DictReader(fp):
            label=record['id']
            assert label not in labels
            labels.add(label)
            row=tuple(sorted(map(Q, record['entries'].split())))
            assert len(set(row))==len(row)==6 and 0 not in row
            for d,e in choose(row,2):
                counts['pairs']+=1
                assert square(1+d*e)
                if d*e<0:
                    continue
                hits=sum(square((1-r/d)*(1-r/e)) for r in row if r not in (d,e))
                assert hits<=1
                occurrences[hits]+=1
            for T in choose(row,3):
                others=[z for z in row if z not in T]
                for d in others:
                    counts['triple_anchor']+=1
                    x,y=sorted(set(others)-{d})
                    inside=min(*T,0)<x<y<max(*T,0)
                    counts['inside']+=inside
                    if not square(d*prod(d-z for z in T)):
                        continue
                    counts['square']+=1
                    if not inside:
                        continue
                    counts['exception']+=1
                    possible=list(candidates(T,d,x,y))
                    assert len(possible)==8
                    print(label, 'triple', *(row.index(z)+1 for z in T), 'anchor', row.index(d)+1)
                    for e in sorted(set(possible)):
                        bad=[j+1 for j,z in enumerate(row) if not square(1+z*e)]
                        print('candidate',e,'times',possible.count(e),'fails',*bad)
                        assert len(bad)==6
    print(len(labels),dict(counts),dict(occurrences))
    assert len(labels)==4388 and counts['pairs']==65820
    assert occurrences=={0:43693,1:11}
    assert counts['inside']==106782 and counts['triple_anchor']==263280 and counts['square']==11 and counts['exception']==2


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    verify(Path(sys.argv[1]))
