
from itertools import permutations,product
from collections import Counter
import math
P=list(permutations(range(1,5)))
regular=set()
for a in P:
 c=(0,)+a
 s={c[i]:c[(i+1)%5] for i in range(5)}
 masks=[sum(1<<j for j in range(5) if (m>>j)&1) for m in range(1,31)]
 def works(h):
  f=lambda i:(2*h-i)%5
  for x in masks:
   v=[2*((x>>i)&1)+((x>>s[i])&1) for i in range(5)]
   if all(v[i]==v[f(i)] for i in range(5)):return False
  return True
 if all(works(h) for h in range(5)):regular.add(a)
def partitions():
 for a in P:
  c=(0,)+a
  s={c[i]:c[(i+1)%5] for i in range(5)}
  for v in product(range(3),repeat=5):
   yield a in regular,[s[i] if j==v[i] else i for i in range(5) for j in range(3)]
ps=list(partitions())
samples=Counter()
cc=0
for name,mode in [('d5all',False),('d5',True)]:
 for l in open(name):
  if not l.startswith('z '):continue
  mask,q,*ev=map(int,l.split()[1:])
  pool=[[3*i+j for j in range(3)] for i in range(5)]
  M=[(pool[e//5].pop(),pool[e%5].pop()) for e in ev]
  assert pool==[[0],[],[],[],[]]
  u=v=0
  for safe,d in ps:
   if mode and not safe:continue
   blocks=[1<<i for i in range(5)]
   for x,y in M:
    i,j=d[x],d[y]
    if blocks[i]!=blocks[j]:
     z=blocks[i]|blocks[j]
     for k in range(5):
      if z>>k&1:blocks[k]=z
   count=len(set(blocks))
   v+=count>1; u+=2**(count-1)-1
  assert q==u and v<=q
  samples[name]+=1;cc+=len(regular if mode else P)*243
print(len(regular),samples,cc,'direct layout checks')
