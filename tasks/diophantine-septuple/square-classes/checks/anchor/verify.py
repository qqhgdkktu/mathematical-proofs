"""Recreate candidate lists and verify all rank and torsion witnesses."""
from height import *
from lift import curve, data
from local import code
from collections import Counter
import atlas as old

from pathlib import Path
assert __debug__
def exact(E):
    assert int(E.elltors()[0])==4
    assert int(E.ellrank()[1])==0
def boundary(a,r,s):
    k=a*a-1
    u,v=sf(k*(r-1)),sf(k*(r-s))
    return (u,sf(u*v),v)
def check(a,entries,box,count):
    k,r,s,_=param(a)
    D=candidates(a)
    if not box:count['support']+=len(D)
    D=filter_local(a,D)
    x,y,z=boundary(a,s,r)
    assert boundary(a,r,s) in D and (x,z,y) in D
    if box:D=[d for d in D if d[0]>0>max(d[1:])]
    assert D==[tuple(d) for d,t in entries]
    count['classes']+=len(D)
    for d,tag in entries:
        assert sf(prod(d))==1
        if isinstance(tag,str):
            assert len(tag) in (3,4) and len(set(tag))==len(tag) and set(tag)<=set(letters)
            exact(aux(a,d,tag))
            count['first']+=1
        else:
            assert isinstance(tag,list)
            assert lift(a,d)==[(u,v) for u,v,lab in tag]
            e,c=data(a,d)
            for u,v,lab in tag:
                ids=tuple(map(int,lab))
                assert len(set(ids))==len(ids)==4 and min(ids)>=0 and max(ids)<=5
                exact(curve(e,c,u,v,ids))
                count['lifts']+=1
            count['second']+=1
def records(file):
    for line in open(file):
        x,row=json.loads(line)
        yield Q(x),row
if __name__=='__main__':
    print("PARI",p.version(),flush=True)
    old.main()
    rows=atlas()
    assert len(rows)==101
    oldset={Q(s.split()[0])for s in Path('witnesses.tsv').read_text().splitlines()}
    assert len(oldset)==419
    assert len({a for row in rows for a in row})==559
    cases=list(records('all.jsonl'))
    assert [a for a,t in cases]==corpus() and len(cases)==140
    cl=Counter()
    for a,t in cases:check(a,t,False,cl)
    print("All orientations",cl,flush=True)
    assert cl=={'support':380,'first':284,'second':3,'lifts':6,'classes':287}
    H=list(records('height.jsonl'))
    assert [a for a,t in H]==list(height(100))
    independent={Q(m,n)for m in range(1,101)for n in range(1,101) if m>3*n}
    assert {a for a,t in H}==independent and len(H)==1015
    print("Height 100. Overlap with 559",len(independent & {a for row in rows for a in row}),flush=True)
    count=Counter()
    for a,t in H:check(a,t,True,count)
    print("Height 100",count)
    assert count=={'first':1024,'second':1,'lifts':2,'classes':1025}
    assert [a for a,items in H if any(isinstance(t,list)for d,t in items)]==[79]
    print("Verified",flush=True)
