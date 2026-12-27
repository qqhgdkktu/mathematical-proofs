"""Reconcile Tables (3), (12), (13), both cutoffs and the exceptional orbit."""
from pathlib import Path
from collections import Counter
import csv
from fractions import Fraction as Q
from math import gcd, prod, isqrt
from audit import good, height

def load(name):
    with open(name, newline='') as f:
        return list(csv.DictReader(f))

def report():
    table, certs = load('bounds.csv'), load('witnesses.csv')
    tex = Path('small-replacements.tex').read_text()
    assert len(table) == 355 and len(certs) == 449
    before, after = Counter(), Counter()
    gaps, survivors, common, heights = [], [], [], []
    for row in table:
        i = row['row']
        A = [Q(row[t]) for t in 'abc']
        h = sorted(map(height,A))
        heights.append(h[-1])
        W = [v for v in certs if v['row']==i]
        failures = {int(v['miss']) for v in W}
        before[6 if 0 in failures else len(failures)] += 1
        b = int(row['bound'])
        after[b] += 1
        for v in W:
            if v['miss']=='0' and v['p_below_three']=='0':
                common.append((i,v['candidate'],h[1]))
        if b>1:
            w = [v['candidate'] for v in W
                 if v['p_below_three' if int(v['miss']) else 'p_below_two']=='0']
            assert len(w)==2
            survivors.append('&'.join([i,*map(str,A),*w]))
            gaps.append(h[1])
    assert min(gaps)==72 and common==[('165','33/56',375)]
    assert sum(h>2000 for h in heights)==167 and max(heights)==173225
    assert sum(v['miss']=='0' for v in certs)==119
    assert max(int(v[k]) for k in ('p_below_two','p_below_three') for v in certs)==73
    assert before=={0:107,1:102,2:25,3:6,6:115}
    assert after=={0:239,1:107,2:8,6:1}
    for label,counts,cols in [('number of bases',after,[0,1,2,6]),
                              ('base tests alone',before,[0,1,2,3,6]),
                              ('with orbit tests',after,[0,1,2,3,6])]:
        assert ('\\text{'+label+'}'+''.join('&'+str(counts[v]) for v in cols)) in tex
    assert survivors==[l.rstrip('\\') for l in tex.splitlines()
                       if l and l[0].isdigit() and l.count('&')==5]
    assert sum(gcd(i,j)==1 for i in range(1,2000) for j in range(1,2000))==2431575
    assert 2*73875010-638+2431575==150180957
    print('Tables (3), (12), (13), height cutoffs and boundary counts agree.')

def examples():
    a,b,c = Q(-375,224),Q(-256,175),Q(399,800)
    k = a*b*c
    d = (a*b,a*c,b*c)
    v = prod(1+x for x in d)
    s = Q(isqrt(v.numerator),isqrt(v.denominator))
    assert s*s==v
    w = Q(33,56)
    us = {((s+e*k)**2-sum(d)-1)/k for e in (-1,1)}
    assert us=={Q(-49,50),w} and all(good(w,u) for u in [a,b,c,0,*us])
    assert 1+w*w==Q(65,56)**2 and 1+w*Q(-49,50)==Q(13,20)**2
    a,b,c = Q(-55,36),Q(-27,20),Q(5,9)
    A,B,C = (36**2*t for t in [a*b,a*c,b*c])
    assert sorted([A,B,C])==[-1100,-972,2673]
    assert 36**2*a*b*c==1485 and A*B*C==53460**2
    assert prod(1296+x for x in [A,B,C])==15876**2
    for p,expected in [(13,[(9,3),(10,0)]),(17,[(12,0)])]:
        assert len({int(x)%p for x in [A,B,C]})==3
        x,y = 0,53460%p
        for i,target in enumerate(expected):
            if i==0:
                slope=int(A*B+B*C+A*C)*pow(2*y,-1,p)
            else:
                slope=(y-53460)*pow(x,-1,p)
            x=(slope*slope-int(A+B+C)-x)%p
            y=(-53460-slope*x)%p
            assert (x,y)==target
    print('Checked the orbit through zero and the reductions in Section 6.')

if __name__=='__main__':
    assert __debug__
    report()
    examples()
