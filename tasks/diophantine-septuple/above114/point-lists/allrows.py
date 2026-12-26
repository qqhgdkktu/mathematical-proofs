"""Combine complete lists and verify all reciprocal scores, by the 210 tests."""
from collections import Counter
import csv, json, pathlib, sys
from fractions import Fraction as F
import five
from expand import rank_rows
from uniqueness import score, inv4
from itertools import combinations as choose
from five import inputs
assert __debug__
rows=inputs(sys.argv[1])
extra=rank_rows(rows,sys.argv[2])
with open('complete.csv') as f:
    earlier={item['id']:item['source'] for item in csv.DictReader(f)}
assert len(earlier)==69
extra2=json.load(open(sys.argv[3]))
assert {x['id'] for x in extra2}=={'S3389','S4106'}
for t in extra2:
    assert tuple(map(F,t['entries']))==rows[t['id']]
sources={**earlier, **{k:'Aharodni, paired heights, section 3' for k in ('S3389','S4106')},
         **{k:'Aharodni, unbounded, Table 1 rank plus present sieve' for k in extra},
         **{k:'263 v1 Appendix A rank plus present sieve' for k in five.CASES}}
assert len(sources)==69+2+47+5==123
for proof in sys.argv[4:]:
    cert=json.load(open(proof)); k=pathlib.Path(proof).stem
    assert k not in sources
    assert cert['conclusion']['rank_upper']==1 and cert['conclusion']['status']=='RANK_ONE'
    assert tuple(map(F,cert['curve']['sextuple']))==rows[k]
    sources[k]='additional rank certificate plus present sieve'
scores=Counter()
data=[]
for k in sorted(sources):
    B=rows[k]
    assert all(-1/r not in B for r in B)
    s=[score(B,-1/r) for r in B]
    data.append((k,sources[k],*s))
    scores.update(s)
print('above 114',[(e[0],j,v,str(-1/rows[e[0]][j-1])) for e in data for j,v in enumerate(e[2:],1) if v>114])
print('distinct rows',len(sources),'partitions',15*len(sources),'scores',scores)
print('at 114',[(e[0],j) for e in data for j,v in enumerate(e[2:],1) if v==114])
with open(f'rows{len(sources)}.csv','w') as f:
    w=csv.writer(f)
    w.writerow(['id','source','N1','N2','N3','N4','N5','N6'])
    w.writerows(data)
