"""Invoke the compiled enumerator. All surviving full-rank candidates are double-checked."""
import subprocess,sys
from collections import Counter
from pathlib import Path
from laws import solve,reduce_rows,system
def scan(bound,n):
 r=subprocess.run([sys.argv[1],str(bound),str(n)],text=True,capture_output=True,check=True)
 rows=[tuple(map(int,l.split()))for l in r.stdout.splitlines()]
 assert len(rows)==len(set(rows)) and all(len(row)==n+1 for row in rows)
 print(bound,n,len(rows),'distinct within tuple',sum(len(set(a[1:]))==n for a in rows),'rank counts',sorted(Counter(a[0]for a in rows).items()),flush=True)
 return rows
for p,n in [(13,4),(29,5),(37,6),(41,7)]:assert not scan(p,n)
A=scan(53,7)
assert len(A)==12 and all(len(set(a[1:]))<7 for a in A)
B=scan(61,7)
assert len(B)==283 and all(a[0]<7 for a in B)
C=scan(73,7)
R=[a for a in C if a[0]==7]
assert len(C)==8559 and len(R)==4
assert R==[tuple(map(int,l.split()))for l in Path('rank7.txt').read_text().splitlines()]
for _,*D in R:
 ok,answer=reduce_rows(*system(D));assert ok and answer[1]==1
print('confirmed four orientation systems of dimension one')
