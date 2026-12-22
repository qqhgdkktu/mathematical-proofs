"""Reproduce the sample exactly and validate the two source ledgers."""
import csv
import hashlib
import json
from fractions import Fraction
from pathlib import Path
from census import normalize

root=Path(__file__).resolve().parent
data=root/'data'

def read(name,sha):
    path=data/name
    assert hashlib.sha256(path.read_bytes()).hexdigest()==sha
    return path

def main():
    first=read('sextuples.csv','d10995b7a9c7158d4530970ab25bce1da10957dc8c75fff2da132891b2ac6496')
    second=read('cxsweep_final.csv','2f771647ab46b7e163746bb086a2f30db0ce22f2f2d03ead06d4ff96be6f4894')
    excluded=set(json.loads(read('excluded.json','e7d6dab0f9a39b6980921306d495169fb82c50f7c54b94c2a27a6df4dbcaeb71').read_text()))
    with first.open() as f:
        rows=list(csv.DictReader(f))
    with second.open() as f:
        cuts=list(csv.DictReader(f))
    assert len(rows)==len(cuts)==4388
    assert {r['id'] for r in rows}=={r['id'] for r in cuts}
    assert len({r['id'] for r in rows})==4388
    small={r['id'] for r in cuts if r['complete']=='True' and r['bound_CX']=='3' and int(r['height'])<=60000}
    assert len(small)==110 and len(excluded)==38 and excluded<=small
    prior=small-excluded
    result=[]
    qsmall=narrow=mixed=0
    for r in rows:
        t=tuple(map(Fraction,r['entries'].split()))
        q,g,b=normalize(t)
        if r['id'] in small:
            assert max(max(abs(x.numerator),x.denominator) for x in t)<=60000
        delta=max(0,*b)-min(0,*b)
        qsmall+=q<=10**7
        narrow+=delta<=10**9
        if q<=10**7 or delta<=10**9 or r['id'] in prior:
            mixed+=min(b)<0<max(b)
            result.append((q,r['id'],int(r['id'] in prior),r['entries']))
    assert (qsmall,narrow,len(prior),len(result),mixed)==(304,385,72,443,218)
    with (root/'sample.csv').open() as f:
        sample=list(csv.reader(f))
    assert sample[0]==['id','in_72','entries']
    assert sample[1:]==[[i,str(b),s] for q,i,b,s in sorted(result)]
    print('Selection reproduced. Small q, small spread, original study, union, mixed signs')
    print(qsmall,narrow,len(prior),len(result),mixed)

if __name__=='__main__':
    main()
