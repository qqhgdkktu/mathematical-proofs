"""Upper bounds on the two signed ranks over the 714 composite additions."""
import csv, subprocess
from collections import Counter
if not __debug__: raise RuntimeError('Assertions required')
with open('additional.csv') as f:
    rows=list(csv.DictReader(f))
assert len(rows)==714
counts=Counter()
records=[]
for start in range(0,len(rows),10):
    block=rows[start:start+10]
    lines=['default(nbthreads,1);setrand(1);']
    for row in block:
        u,v,w=[int(row[j]) for j in ('u','v','w')]
        for sign in [1,-1]:
            a,b=2*sign*u*v,w*w
            lines.append(f'E=ellminimalmodel(ellinit([0,{a+b},0,{a*b},0]));r=ellrank(E);print([r[1],r[2],r[3]])')
    p=subprocess.run(['gp','-q','-s','128M'],text=True,input='\n'.join(lines)+'\n',capture_output=True,check=True)
    import json
    assert not p.stderr,(start,p.stderr)
    results=[json.loads(i) for i in p.stdout.splitlines()]
    assert len(results)==2*len(block)
    for row,plus,minus in zip(block,results[::2],results[1::2]):
        counts[plus[1]==0,minus[1]==0]+=1
        records.append([row[k] for k in ('w','u','v','m','n')]+plus+minus)
    if start%200==0:print(start,counts,flush=True)
for path,subset in [('signed.csv',records),('joint-composite.csv',[r for r in records if r[6]==r[9]==0])]:
    with open(path,'w') as f:
        c=csv.writer(f,lineterminator='\n')
        c.writerow('w u v m n plus_lower plus_upper plus_s minus_lower minus_upper minus_s'.split())
        c.writerows(subset)
print(counts)
