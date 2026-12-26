"""Branch-set noncollision and boundary checks. No global novelty claim."""
import csv, json, sys
from itertools import combinations as choose
from fractions import Fraction as F
from collections import Counter
from pathlib import Path
from five import inputs, CASES, sq

def inv4(t):
    a,b,c,d=t
    def det(x,y): return x.numerator*y.denominator-x.denominator*y.numerator
    u=det(a,c)*det(b,d)
    v=det(a,d)*det(b,c)
    return F((u*u-u*v+v*v)**3, (u*v*(u-v))**2)

def score(B,z):
    A=tuple(B)+(z,)
    assert z and z not in B
    vals=[[1+i*j for j in A] for i in A]
    ans=0
    for i,j in choose(range(7),2):
        if not sq(vals[i][j]): continue
        for d,e in choose(set(range(7))-{i,j},2):
            ans+=sq(vals[i][d]*vals[j][d]) and sq(vals[i][e]*vals[j][e])
    return ans

if __name__=='__main__':
    rows=inputs(sys.argv[1])
    targets=set(CASES)|{'S1190','S3820','S2717','S3206','S3389','S4106'}
    idx={k:Counter(inv4(t) for t in choose(rows[k],4)) for k in targets}
    record={k:set() for k in targets}
    for name,v in rows.items():
        first=inv4(v[:4])
        cand=[k for k in targets if first in idx[k]]
        if cand:
            full=Counter(inv4(t) for t in choose(v,4))
            for k in cand:
                if idx[k]==full:
                    record[k].add(name)
    for k in sorted(record):
        assert record[k]=={k},(k,record[k])
        print(k,'unique j multiset',sorted(record[k]),'reciprocal scores',*[score(rows[k],-1/r) for r in rows[k]])
    known=set(r['id'] for r in csv.DictReader(open('complete.csv')))|set(CASES)|{'S3389','S4106'}
    assert len(known)==76
    scores=Counter(score(rows[k],-1/r) for k in known for r in rows[k] if -1/r not in rows[k])
    print('76 rows',scores,'score>114',sum(n for v,n in scores.items() if v>114))
    for arg in sys.argv[2:]:
        data=json.load(open(arg))
        assert len(data)==2
        for row in data:
            assert tuple(map(F,row['entries']))==rows[row['id']]
        print('additional rows match',sorted(r['id'] for r in data))
