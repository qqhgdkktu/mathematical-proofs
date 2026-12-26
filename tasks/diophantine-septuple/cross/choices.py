"""Finite order checks, independent of the two optimization routines."""
from itertools import combinations as choose, product
from pathlib import Path
import csv
import sys


def edge(x, y):
    return min(x,y)*10+max(x,y)


def verify_zero():
    vertices = set(range(1,8))
    fixed = (2457,3417,2536,3516)
    switches = ((1735,1745),(1246,1256),(6724,6734))
    for left,right in switches:
        base = vertices - set(map(int,str(left)[2:]+str(right)[2:]))
        assert len(base)==4 and {1,7} <= base
    for j in (1,2,3):
        for choice in product(*switches):
            known = set()
            links = []
            for mark in fixed+choice:
                x,y,d,e = map(int,str(mark))
                assert x<y and d<e and len({x,y,d,e})==4
                cuts = (vertices-{x,y,d,e}) | {j+0.5}
                assert any(d<r<e for r in cuts) or sum(r<d for r in cuts)%2
                inner = (x,y) if mark in fixed else (d,e)
                assert min(cuts)<min(inner) and max(inner)<max(cuts)
                known.add(edge(x,y))
                for r in d,e:
                    link={edge(x,r),edge(y,r)}
                    assert 17 not in link
                    links.append(link)
            for _ in range(21):
                for link in links:
                    if link&known:
                        known.update(link)
            assert known=={edge(i,h) for i,h in choose(vertices,2)}
    print('Zero edge: 24 choices of switches and sign pattern, all pass.')


def verify_blocks():
    for j in range(8):
        B = tuple(t for t in range(-j,8-j) if t)
        seen = set()
        sizes = []
        for sign in (-1,1):
            order = tuple(sorted(t*sign for t in B))
            x,d = order[:2]
            if d>0:
                continue
            for y in order[2:]:
                pool = set(order)-{x,d,y}
                # Keep the most negative (leftmost) cut fixed if present.
                omit = {min(pool)} if min(pool)<0 else set()
                if y==max(order) and max(pool)>0:
                    omit.add(max(pool))
                choices = sorted(pool-omit,reverse=True)
                if len(choices)<3:
                    continue
                sizes.append(len(choices))
                previous = None
                for e in choices:
                    T = pool-{e}
                    assert x<d<y and d<min(T|{0})
                    assert any(d<t<e for t in T|{0})
                    assert min(T|{0})<e<max(T|{0}) or e==max(order)
                    assert min(T|{0})==min(pool|{0})
                    if previous is not None:
                        old, = previous-T
                        new, = T-previous
                        assert old<new
                    previous = T
                    mark = (frozenset((sign*x,sign*y)),frozenset((sign*d,sign*e)))
                    assert mark not in seen
                    seen.add(mark)
        print(j,'negative entries, disjoint block sizes',sorted(sizes))



def control():
    from fractions import Fraction as Q
    from math import prod
    B = tuple(map(Q,'-5/13 -3/13 75881/224181 6929/8349 1 28/13 101/39'.split()))
    x,*rest,y = B
    assert min(1+i*j for i,j in choose(B,2)) == Q(2,507)
    assert 1+x*rest[0]==Q(184,169)
    regular = []
    interior = []
    for T in choose(rest,3):
        S = (x, *T, y)
        R = (sum(S)-prod(S))**2-4*(1+sum(prod(t) for k in (2,4) for t in choose(S,k)))
        assert R>=0
        tag = ''.join(str(B.index(v)+1) for v in T)
        if R==0:
            regular.append(tag)
        cuts = (0,*T)
        d,e = sorted(set(rest)-set(T))
        if min(cuts)<d<e<max(cuts):
            interior.append(tag)
            if R!=0:
                assert not any(d<z<e for z in cuts)
                assert sum(z<d for z in cuts)%2==0
    assert regular==['236','246'] and interior==['236','246','256']
    print('Control for pair 17, regular triples',regular,'interior unused entries',interior)


def compare(directory):
    a=Path(directory)
    low = {}
    for line in (a/'counts.log').read_text().splitlines()[1:]:
        j,z,u,b,*states = map(int,line.split())
        assert len(states)==21
        low[j,z,u] = b
    assert len(low)==14
    for line in (a/'second.log').read_text().splitlines()[1:]:
        j,z,b,c = map(int,line.split())
        assert low[j,z,1]==b and low[j,z,0]==c
    assert min(low.values())==123
    assert min(v for (j,z,u),v in low.items() if not z)==125
    assert min(v for (j,z,u),v in low.items() if not u)==143
    print('Agreement on all 14 optima, lower bounds 123 / 125 / 143.')
    rows = (a/'ledger.log').read_text().splitlines()[:4388]
    total = 0
    with (a/'rows.csv').open(newline='') as source:
        for record,line in zip(csv.DictReader(source),rows,strict=True):
            ident,eq,gen = line.split()
            assert (ident,eq,gen)==tuple(record[k] for k in ('id','L_equal','genus_five'))
            tags=record['T|xy_at_L1'].split()
            assert len(tags)==len(set(tags))==int(eq)
            for tag in tags:
                T,xy=tag.split('|')
                assert len(T)==3 and len(xy)==2 and len(set(T+xy))==5
            assert int(gen)+int(eq)==210
            total+=int(gen)
    assert total==899073
    print('Agreement on 4388 conditional counts, sum 899073.')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    control()
    verify_zero()
    verify_blocks()
    compare(sys.argv[1] if len(sys.argv)>1 else '.')
