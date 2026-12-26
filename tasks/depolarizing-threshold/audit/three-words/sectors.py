"""Cross-check every orbit and coverage of the sector logs, including 7,8.
This discrete check does not replace recomputing the determinant signs.
"""
from pathlib import Path
from collections import Counter
import ast,re
from audit_tri import classes
from tri import types,charges
if not __debug__:raise RuntimeError('Assertions required')
logs=Path(__file__).parent/'logs'
seen={}
for item in [logs/'tri.log',logs/'seven.log',*sorted(logs.glob('eight-*.log'))]:
    for row in item.read_text().splitlines():
        if row.startswith('PASS ('):
            m=re.fullmatch(r'PASS (\(.+?\)) (\[.+?\]) (\d+) (\d+) (\d+)',row)
            assert m
            p,v,d,l,k=m.groups()
            label=(ast.literal_eval(p),tuple(ast.literal_eval(v)))
            assert label not in seen
            seen[label]=tuple(map(int,[d,l,k]))
assert len(seen)==443
assert sum(s[1] for s in seen.values())==286403
assert sum(s[2]!=0 for s in seen.values())==13
nr=0
for n in range(3,9):
    d=2**n
    total=0
    for p in types(n):
        support,expected,silent=classes(p)
        refs=set(v[0] for v in expected.values())
        for words,target,orbits in charges(*p):
            assert tuple(words)==support
            label,all_orbits,_=expected[tuple(target)]
            refs.remove(label)
            want=Counter(v for v in all_orbits if v!=(0,))
            assert want==Counter(tuple(sorted(i*d+j for i,j in v)) for v in orbits)
            if p==(1,1,1) and target==[3,5,6]:
                assert len(orbits)==15
            else:
                r,l,k=seen.pop((p,tuple(target)))
                assert r==len(orbits) and l==(r+1)*(r+2)//2 and 0<=k<=l
            total+=1
        assert not refs
    nr+=total
    print('PASS n, representatives',n,total,flush=True)
assert nr==444 and not seen
print('PASS every compressed basis, 443 ordinary log entries + 1 critical sector')
