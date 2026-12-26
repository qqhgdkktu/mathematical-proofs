"""Enumerate supports under permutations of sites/words and independent bit flips.
No claim of inequivalence under general local unitaries.
"""
from itertools import permutations,combinations_with_replacement
from collections import Counter
from flint import fmpz_mat
if not __debug__:raise RuntimeError('Assertions required')
# Orient each nonconstant column so that the last of the four rows has bit 0.
def flip(c):return c if c<8 else c^15
def act(p,c):return flip(sum(((c>>j)&1)<<i for i,j in enumerate(p)))
group=[tuple(act(p,i) for i in range(8)) for p in permutations(range(4))]
def inventory(n):
    cnt=Counter()
    for cols in combinations_with_replacement(range(1,8),n):
        rows=[sum(((c>>i)&1)<<j for j,c in enumerate(cols)) for i in range(4)]
        if len(set(rows))<4:continue
        if min(tuple(sorted(p[c] for c in cols)) for p in group)!=cols:continue
        rank=fmpz_mat([[(c>>i)&1 for c in cols] for i in range(3)]).rank()
        assert rank in [2,3]
        rect=len(set(cols))==2 and all(c.bit_count()==2 for c in cols)
        assert rect==(rank==2)
        if rect:
            x,y=sorted(Counter(cols).values())
            cnt['two']+=1
            if x==1:
                assert any({r^(1<<j) for r in rows}==set(rows) for j in range(n))
                cnt['rotate']+=1
            else:
                print('rectangle',n,(x,y),rows)
        else:cnt['three']+=1
    assert cnt['two']==n//2 and cnt['rotate']==1
    print('active sites',n,'support orbits',cnt['two']+cnt['three'],dict(cnt))
if __name__=='__main__':
    for n in range(3,7):inventory(n)
