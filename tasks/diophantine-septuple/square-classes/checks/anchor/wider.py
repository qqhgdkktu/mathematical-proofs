"""Verify the other real sign chambers as well as the ordered records."""
from verify import *
H=list(records('height.jsonl'))
extra=list(records('additional.jsonl'))
assert [a for a,r in H]==[a for a,r in extra]==list(height(100))
both=Counter()
stages=[0,0]
for (a,x),(_,y) in zip(H,extra):
    assert all(d[0]>0>max(d[1:]) for d,label in x)
    assert all(min(d)>0 for d,label in y)
    check(a,sorted(x+y),False,both)
    stages[0]+=len(y)
    stages[1]+=sum(isinstance(tag,list)for d,tag in y)
print('extra classes, extra second descents',*stages)
print('all real chambers',both)
print('extra second descent parameters',[str(a)for a,v in extra if any(isinstance(t,list)for d,t in v)])
atlas_set={a for row in atlas() for a in row}
assert len(atlas_set)==559
total=atlas_set|{a for a,_ in H}
assert len(total)==1538
print('distinct parameters in both lists',len(total))
for a in total:
    assert a>0 and a not in (1,3)
    k,r,s,_=param(a)
    for endpoint in [s]+([r] if a>3 else []):
        assert all(map(square,checks(a,endpoint)[:3]))
        assert checks(a,endpoint)[-1]==0
        assert k*(endpoint-1)*(s-r)
print('smooth rational boundary controls passed')
