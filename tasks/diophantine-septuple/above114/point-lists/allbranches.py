"""A necessary geometric isomorphism test by all 15 four-point j invariants."""
from collections import Counter
import csv,sys
from itertools import combinations as choose
from five import inputs
from uniqueness import inv4
rows=inputs(sys.argv[1])
targets={e['id'] for e in csv.DictReader(open(sys.argv[2]))}
def key(B):
 return tuple(sorted(inv4(T) for T in choose(B,4)))
seen={}
for k,B in rows.items():
 seen.setdefault(key(B),[]).append(k)
collisions=[keys for keys in seen.values() if len(keys)>1 and targets.intersection(keys)]
print('Catalogue size',len(rows),'target rows',len(targets),'distinct invariant multisets',len(seen),'target collisions',collisions)
