"""Re-use the local Dec 21 quartic search for the newly selected inputs."""
import sys
from pathlib import Path
from itertools import combinations as choose
from collections import Counter
import importlib.util
root=Path(sys.argv[1])
sys.path.insert(0,str(root))
from off_surface import source
from hybrid import Q, sq, signature, complete
from irregular import points
bank=source(sys.argv[2])
old={signature(f) for t in bank for f in choose(t,5)}
free={tuple(map(Q,row.split()[1:])) for row in open("compare.log") if row.startswith("TARGET ")}
print("seeds",len(free),"in 4727",len(free&old),"outside",len(free-old),flush=True)
l=int(sys.argv[3])
C=Counter()
for t in sorted(free):
    seen=set()
    U,V=complete(t)
    C['P6']+=len(U)
    C['R5']+=len(V)
    found=U|V
    for i,d in enumerate(t):
        b=t[:i]+t[i+1:]
        for x in points(b,d,l):
            C["images"]+=1
            if not x or x in t or x in seen:continue
            seen.add(x)
            C["tested"]+=1
            if all(sq(1+x*y) for y in t):found.add(x)
    for x in found:
        assert x and x not in t and all(sq(1+x*y) for y in t)
        C["six"]+=1
        print("six",*t,x)
    for x,y in choose(found,2):
        if sq(1+x*y):
            print("SEVEN",*t,x,y)
            C["seven"]+=1
print("radius",l,dict(C),"six",C["six"],"seven",C["seven"])
