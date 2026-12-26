"""Twenty-one genus-two covers including branch points, Python 3.10+."""
from itertools import combinations as choose
from collections import Counter
from math import comb

# Symbols 0 through 5 mean the six linear factors. Symbol 6 means the constant 1.
rows = """23 05 13 04 02 56 14 01 03 06 35 26 36 25 34 12 16 15 45 46 24"""
def design(row):
    for H, ab in zip(choose(range(7),5),row.split(),strict=True):
        a,b = map(int,ab)
        assert a in H and b in H and a<b
        yield ({a,b},set(H)-{a},set(H)-{b})

def partitions(n):
    if n==0:
        yield ()
    else:
        for t in partitions(n-1):
            for j in range(max(t,default=-1)+2):
                yield t+(j,)

def passes(words,labels,root):
    # At a branch point only the unramified nontrivial word is tested.
    for w in words:
        if root not in w and any(e%2 for e in Counter(labels[i] for i in w).values()):
            return False
    return True

def check(design_row,sign=None):
    cases=Counter()
    for k in range(-1,6):
        for part in partitions(7-(k>=0)):
            labels=part if k==-1 else part[:k]+(99,)+part[k:]
            s=part[:-1].count(part[-1]) + int(k>=0)
            p=sum(comb(c,2) for c in Counter(part[:-1]).values())+5*int(k>=0)
            # At most one old zero pair. The extra term is at most s-1.
            bound=90+4*p+s*comb(max(0,s-1),2)+max(0,s-1)
            if bound<=114:continue
            if sign and k>=0 and bound==115:
                if k in (0,5) or labels[6]!=labels[5 if k<sign else 0]:continue
            assert any(passes(w,labels,k) for w in design(design_row)),(k,labels,bound)
            cases[k>=0]+=1
    print('nonbranch',cases[False],'branch',cases[True])

if __name__=='__main__':
    check(rows)
