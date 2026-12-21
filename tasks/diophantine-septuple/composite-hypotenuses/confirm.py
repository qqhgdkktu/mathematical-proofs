"""Recompute the dimensions on the composite additions by PARI/GP."""
import csv, subprocess,sys
from math import gcd,isqrt
from pathlib import Path
assert __debug__
def rows(path):
    with open(path) as f:
        return [tuple(map(int,x)) for x in list(csv.reader(f))[1:]]
def prime(w):
    return not any(w%p==0 for p in range(2,isqrt(w)+1))
allrows=rows('triples.csv')
pairs={(m,n) for m in range(2,317) for n in range(1,m) if m*m+n*n<=100000 and m%2!=n%2 and gcd(m,n)==1}
assert len(pairs)==len(allrows)==15919
for w,u,v,m,n,*_ in allrows:
    pairs.remove((m,n))
    assert (w,u,v)==(m*m+n*n,m*m-n*n,2*m*n)
old=rows('prime-excluded.csv')
assert len(old)==1012 and all(prime(r[0]) for r in old)
sel=[r for r in allrows if r[8:10]==(2,2) and isqrt(r[0])**2!=r[0]]
extra=[r for r in sel if not prime(r[0])]
assert len(sel)==1224 and len(extra)==714
assert {r[:3] for r in sel if prime(r[0])}=={r[:3] for r in old if r[5]==2}
assert len({r[:3] for r in sel+old})==1726
print('Prime exclusions 1012, new composite exclusions 714, union 1726.',flush=True)
cases=extra+[r for r in allrows if r[0] in (5365,45305) and r[8]==2 and r[9]>2]
for start in range(0,len(cases),20):
    block=cases[start:start+20]
    lines=['default(nbthreads,1);setrand(1);']
    expected=[]
    for w,u,v,m,n,k,d,sq,d4,d2,*rest in block:
        for j,h in [(4,d4),(2,d2)]:
            a,b=u**j,v**j
            lines.append(f'E=ellminimalmodel(ellinit([0,{a+b},0,{a*b},0]));print(#ell2cover(E))')
            expected.append(h)
    p=subprocess.run(['gp','-q','-s','128M'],text=True,input='\n'.join(lines)+'\n',capture_output=True,check=True)
    assert not p.stderr and list(map(int,p.stdout.splitlines()))==expected,(start,p.stderr,p.stdout,expected)
    if start%200==0:print('checked',start+len(block),flush=True)
print('Dimension pairs checked',len(cases),'including',len(extra),'composite exclusions.')
